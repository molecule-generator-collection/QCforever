"""ORCA output excerpts and workflow tests; no ORCA installation is required."""

import os
from pathlib import Path
import pickle
import re
import shutil
import sys
from contextlib import chdir

import numpy as np
import pytest

from qcforever.orca_run import Exe_Orca, OrcaRunPack
from qcforever.orca_run.parse_log import parse_log
from qcforever.util import job_cleanup, job_timeout


FIXTURES = Path(__file__).parent / 'fixtures' / 'orca'


@pytest.fixture
def job(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(OrcaRunPack.check_resource, 'respec_cores', lambda value: value)
    source = tmp_path / 'water.xyz'
    source.write_text('3\n0 1\nO 0 0 0\nH 0 0 .96\nH .92 0 -.24\n')
    result = OrcaRunPack.OrcaDFTRun('B3LYP', 'STO-3G', 1, 'energy', source)
    result.mem = '1GB'
    return result


@pytest.fixture
def launcher(monkeypatch):
    calls = []

    def launch(name, *_):
        route = Path(f'{name}.inp').read_text()
        calls.append((name, route))
        fixture = 'cation.txt' if name.endswith(('_VIP', '_AIP', '_VEA', '_AEA')) else 'water.txt'
        text = (FIXTURES / fixture).read_text()
        if name.endswith(('_TD', '_TDopt', '_Emission')):
            text += '\n' + (FIXTURES / 'tddft.txt').read_text()
        if name.endswith(('_AIP', '_AEA')):
            text += '\nTHE OPTIMIZATION HAS CONVERGED\n'
        if 'NACME true' in route:
            text += ('\nCARTESIAN NON-ADIABATIC COUPLINGS\n'
                     '         <GS|d/dx|ES>\n'
                     '      with built-in ETFs\n'
                     ' 1 O :  -3.0D-1   0.0   0.0\n'
                     ' 2 H :   0.2      0.0   0.0\n'
                     ' 3 H :   0.1      0.0   0.0\n'
                     '\nRMS NACs ... 0.1247219129\nMAX NAC ... 0.3\n')
        Path(f'{name}.log').write_text(text)
        Path(f'{name}.gbw').write_text('checkpoint')
        Path(f'{name}.tmp').write_text('temporary')
        return 'normal'

    monkeypatch.setattr(Exe_Orca, 'exe_Orca', launch)
    return calls


def test_closed_and_open_shell_properties():
    water = parse_log(FIXTURES / 'water.txt')
    water.check(optimize=True)
    assert water.energy() == [-75.323553799694, 0]
    assert water.orbitals()['homolumo'] == pytest.approx(12.2642806266)
    assert water.dipole()[-1] == pytest.approx(1.592941334)
    assert np.linalg.norm(water.dipole()[:3]) == pytest.approx(water.dipole()[-1])
    assert water.polar()['polar_iso'] == pytest.approx(0.4313131565)
    assert water.quadrupole()['quadrupole_iso'] == pytest.approx(-5.281643535)
    ion = parse_log(FIXTURES / 'cation.txt')
    assert ion.energy()[1] == pytest.approx(0.002195)
    mo = ion.orbitals()
    assert len(mo['Alpha_MO'][0]) == 5
    assert len(mo['Beta_MO'][0]) == 4
    assert mo['homolumo'] == pytest.approx([17.2191747368, 6.6145709801])
    assert sum(ion.charges()[1]) == pytest.approx(1.0)


def test_vibrations_and_thermochemistry():
    result = parse_log(FIXTURES / 'water.txt').frequencies()
    assert len(result['freq']) == len(result['IR']) == len(result['Raman']) == 9
    assert result['IR'][-3:] == [2.73, 69.41, 53.48]
    assert result['Raman'][-3:] == pytest.approx([9.732553, 38.934224, 19.478787])
    assert np.shape(result['freqmode']) == (3, 9, 3)
    assert result['Ezp'] == pytest.approx(-75.30200196)
    assert result['E_free'] == pytest.approx(-75.31985227)
    assert result['Si'] == pytest.approx(45.5191352552)


def test_orca6_absorption_table():
    rows = parse_log(FIXTURES / 'tddft.txt').transitions()
    assert rows == [(1, 121.7, 0.001524730), (2, 105.1, 0.0), (3, 88.3, 0.069604279)]


def test_final_block_is_selected_and_incomplete_quadrupole_is_unavailable(tmp_path):
    path = tmp_path / 'multiple.log'
    path.write_text((FIXTURES / 'water.txt').read_text() + '\nFINAL SINGLE POINT ENERGY -80.5\n'
                    'QUADRUPOLE MOMENT\nMethod : SCF\n')
    parsed = parse_log(path)
    assert parsed.energy()[0] == -80.5
    assert parsed.quadrupole()['quadrupole'] is None
    assert parsed.quadrupole()['quadrupole_info']['status'] == 'unavailable'


@pytest.mark.parametrize('memory,cores,expected', [('4GB', 4, 750), ('2048MB', 2, 768), ('1GiB', 1, 805)])
def test_total_memory_is_converted_to_per_process_budget(memory, cores, expected):
    assert OrcaRunPack.memory_per_core(memory, cores) == expected


@pytest.mark.parametrize('value', ['0GB', '-4GB', 'NaN', '2', '2GB\n! HF'])
def test_invalid_memory_is_rejected(value):
    with pytest.raises(ValueError):
        OrcaRunPack.memory_per_core(value, 1)


@pytest.mark.parametrize('options', ['KTLC-BLYP-Pred', 'optconf=pm6',
    'optconf=(conf_relax=pm6)', 'stable=anything', 'opt=bad', 'energy=anything', 'uv=', 'nac=2'])
def test_unsupported_requests_do_not_launch(job, launcher, options):
    if options.startswith('KTLC'):
        job.functional = options
    else:
        job.value = options
    result = job.run_orca()
    assert result['log'] == 'error'
    assert launcher == []
    assert not Path('water').exists()


@pytest.mark.parametrize('option', ['optconf energy', 'optconf=xtb energy',
                                  'optconf=(conf_gen=low, laqa=off) energy'])
def test_conformer_default_is_xtb(job, option):
    job.value = option
    options = job._options()
    assert options['optconf'] == 'xtb'
    assert job._search_config.profile == 'low'


def test_complete_workflow_uses_optimized_geometry_and_keeps_electronic_state(job, launcher):
    job.value = 'opt energy homolumo dipole cden polar vip vea aip aea uv fluor=1 freq nmr'
    job.nmr_reference = {'H': 31.9}
    job.pklsave = True
    result = job.run_orca()
    assert result['log'] == 'normal', result
    assert result['vip'][0] == pytest.approx(9.5970772297)
    assert result['vea'][0] == pytest.approx(-result['vip'][0])
    assert result['aip'][0] == pytest.approx(result['vip'][0])
    assert result['aea'][0] == pytest.approx(result['vea'][0])
    assert result['fluor_state']['root'] == 1
    assert result['nmr'][1][1:] == pytest.approx([-0.199, -0.2])
    assert result['nmr_shielding'][1][0] == pytest.approx(289.983)
    assert result['charge'] == 0 and result['multiplicity'] == 1
    ion_inputs = dict(launcher)
    assert '* xyz 1 2' in ion_inputs['water_AIP']
    assert '* xyz -1 2' in ion_inputs['water_AEA']
    assert '-0.052317' in ion_inputs['water_VIP']
    for name in ('water_VIP', 'water_VEA', 'water_TD', 'water_TDopt'):
        assert '%moinp "water.gbw"' in ion_inputs[name]
    assert '%moinp "water_VIP.gbw"' in ion_inputs['water_AIP']
    assert '%moinp "water_VEA.gbw"' in ion_inputs['water_AEA']
    assert '%moinp "water_TDopt.gbw"' in ion_inputs['water_Emission']
    assert 'NumFreq' in ion_inputs['water_freq']
    assert 'LibXC(B3LYP/G)' in ion_inputs['water']
    assert ion_inputs['water_nmr'].index('* xyz') < ion_inputs['water_nmr'].index('%eprnmr')
    assert Path('water/water.gbw').exists()
    assert Path('water/water.xyz').exists()
    assert not Path('water/water.tmp').exists()
    with Path('water/water.pkl').open('rb') as stream:
        assert pickle.load(stream) == result


@pytest.mark.parametrize('options, source, root', [
    ('nac', 'water', 1),
    ('opt nac', 'water', 1),
    ('fluor nac', 'water_TDopt', 1),
    ('fluor=(state=2, nac)', 'water_TDopt', 2),
    ('nac fluor=(state=2, nac)', 'water_TDopt', 2),
])
def test_nac_uses_source_geometry_and_orbitals(job, launcher, options, source, root):
    job.value = options
    result = job.run_orca()
    assert result['log'] == 'normal', result
    assert result['NAC'] == [0.3, 0.1247219129]
    assert result['NAC_vector'] == [[-.3, 0., 0.], [.2, 0., 0.], [.1, 0., 0.]]
    assert result['NAC_info'] == {'unit': 'bohr^-1', 'atoms': ['O', 'H', 'H'], 'root': root}
    (name, route), = [(name, route) for name, route in launcher if 'NACME true' in route]
    assert name == source + '_nac'
    assert f'%moinp "{source}.gbw"' in route
    assert f'IRoot {root}' in route and 'ETF true' in route and 'TDA false' in route
    assert ' Opt' not in route
    if options == 'nac':
        assert 'H 0.920000000000' in route
    else:
        assert '-0.052317' in route


def test_nac_uses_root_tracked_during_fluorescence_optimization(job, launcher, monkeypatch):
    job.value = 'freq fluor=(state=2, nac, freq)'
    launch = Exe_Orca.exe_Orca

    def follow_root(name, *args):
        status = launch(name, *args)
        if name.endswith('_TDopt'):
            log = Path(f'{name}.log')
            log.write_text(log.read_text() + '\nThe IROOT now is:             ... 2\n'
                           'The IROOT now is:             ... 1\n')
        if name.endswith('_TDopt_freq'):
            log = Path(f'{name}.log')
            log.write_text(log.read_text().replace('RAMAN SPECTRUM', 'SKIPPED RAMAN'))
        return status

    monkeypatch.setattr(Exe_Orca, 'exe_Orca', follow_root)
    result = job.run_orca()
    assert result['log'] == 'normal', result
    assert result['fluor_state']['root'] == result['NAC_info']['root'] == 1
    inputs = dict(launcher)
    assert 'IRoot 2' in inputs['water_TDopt']
    assert 'IRoot 1' in inputs['water_TDopt_nac']
    excited_freq = inputs['water_TDopt_freq']
    assert 'IRoot 1' in excited_freq and 'NumFreq' in excited_freq
    assert '%moinp "water_TDopt.gbw"' in excited_freq
    assert 'IRoot' not in inputs['water_freq']
    assert result['fluor_freq']['root'] == 1 and result['fluor_freq']['Raman'] == []
    assert len(result['Raman']) == len(result['freq']) == 9


def test_fluor_stable_scans_excited_root_and_uses_selected_geometry(job, launcher, monkeypatch):
    job.value = 'fluor=(state=2, stable, nac)'
    launch = Exe_Orca.exe_Orca

    def model(name, *args):
        result = launch(name, *args)
        log = Path(name + '.log')
        if name == 'water_TDopt_freq':
            log.write_text(re.sub(r'(?m)^( +6: +)([0-9.]+)( cm\*\*-1)', r'\g<1>-\2\3', log.read_text()))
        if '_sp_' in name and name.endswith('_minus'):
            log.write_text(log.read_text() + '\nFINAL SINGLE POINT ENERGY -76.0\n')
        if name == 'water_TDopt_stable_1_minus':
            log.write_text(log.read_text() + '\nThe IROOT now is: ... 1\n')
        return result

    monkeypatch.setattr(Exe_Orca, 'exe_Orca', model)
    result = job.run_orca()
    assert result['log'] == 'normal', result
    assert result['fluor_stable'] and result['fluor_freq']['root'] == 1
    inputs = dict(launcher)
    assert 'EnGrad' in inputs['water_TDopt_stable_1_sp_reference']
    assert 'IRoot 2' in inputs['water_TDopt_stable_1_sp_1_minus']
    assert '%moinp "water_TDopt_stable_1_sp_1_minus.gbw"' in inputs['water_TDopt_stable_1_minus']
    assert 'IRoot 1' in inputs['water_TDopt_stable_1_minus_nac']
    assert '%moinp "water_TDopt_stable_1_minus.gbw"' in inputs['water_Emission']


def test_incomplete_nac_is_retried(job, launcher, monkeypatch):
    job.value = 'nac'
    launch = Exe_Orca.exe_Orca

    def incomplete(name, *args):
        status = launch(name, *args)
        if name.endswith('_nac'):
            log = Path(f'{name}.log')
            log.write_text(log.read_text().replace(' 3 H :   0.1      0.0   0.0\n', ''))
        return status

    with monkeypatch.context() as patch:
        patch.setattr(Exe_Orca, 'exe_Orca', incomplete)
        failed = job.run_orca()
    assert failed['log'] == 'error' and failed['jobname'] == 'water_nac'
    assert failed['reuse_report']['failed'] == 1
    recovered = job.run_orca()
    assert recovered['log'] == 'normal', recovered
    assert recovered['reuse_report']['reused'] == 1
    assert [name for name, _ in launcher] == ['water', 'water_nac', 'water_nac']


def test_conformer_search_uses_xtb_and_preserves_charge_and_spin(job, launcher, monkeypatch):
    from qcforever.conformer_search import conformer_search
    seen = []

    def search(filename, charge, mult, method, *_):
        seen.append((filename, charge, mult, method))
        return {'state': 'succeeded'}

    monkeypatch.setattr(conformer_search, 'run_conformer_search', search)
    monkeypatch.setattr(conformer_search, 'read_selected_structure', lambda _: (
        ['O', 'H', 'H'], [0, 0, 0.92], [0, 0, 0], [0, 0.96, -0.24], 0, 1, [], []))
    job.value = 'optconf energy'
    job.SpecTotalCharge = 1
    job.SpecSpinMulti = 2
    result = job.run_orca()
    assert result['log'] == 'normal'
    assert seen[0][1:] == (1, 2, 'xtb')
    assert '* xyz 1 2' in launcher[0][1]
    assert result['optconf'] is True


def test_search_failure_is_reported_without_silent_fallback(job, launcher, monkeypatch):
    from qcforever.conformer_search import conformer_search

    def fail(*_):
        raise RuntimeError('xTB not installed')

    monkeypatch.setattr(conformer_search, 'run_conformer_search', fail)
    job.value = 'optconf energy'
    result = job.run_orca()
    assert result['log'] == 'error'
    assert result['optconf'] is False
    assert result['conformer_search']['state'] == 'failed'
    assert launcher == []


@pytest.mark.parametrize('functional', ['KTLC-BLYP-BO', 'KTLC-PBE-BO'])
def test_ktlc_uses_selected_conformer_then_applies_mu_to_properties(job, launcher, monkeypatch, functional):
    from qcforever.conformer_search import conformer_search
    from qcforever.orca_run.parse_log import EH_TO_EV

    monkeypatch.setattr(conformer_search, 'run_conformer_search', lambda *args: {'state': 'succeeded'})
    monkeypatch.setattr(conformer_search, 'read_selected_structure', lambda _: (
        ['O', 'H', 'H'], [0, 0, .92], [0, 0, 0], [0, 1.02, -.24], 0, 1, [], []))
    launch = Exe_Orca.exe_Orca
    parent = parse_log(FIXTURES / 'water.txt')

    def simulate(name, *args):
        status = launch(name, *args)
        if name.endswith('_KTLC_001_VIP'):
            raise Exe_Orca.OrcaExecutionError(name, 1, name + '.log', 'SCF did not converge')
        if '_KTLC_' in name and name.endswith('_VIP'):
            residual = .002 if name.endswith('_002_VIP') else .1
            energy = parent.energy()[0] - parent.homo() + residual / EH_TO_EV
            path = Path(name + '.log')
            path.write_text(re.sub(r'(FINAL SINGLE POINT ENERGY\s+)[-\d.]+',
                                   lambda m: f'{m[1]}{energy:.12f}', path.read_text()))
        return status

    monkeypatch.setattr(Exe_Orca, 'exe_Orca', simulate)
    job.functional = functional
    job.value = 'optconf opt homolumo vip fluor'
    result = job.run_orca()
    assert result['log'] == 'normal', result
    report = result['functional_parameter_optimization']
    assert report['state'] == 'converged' and report['valid_evaluations'] == 2
    assert report['error_ev'] == pytest.approx(.002, abs=1e-9)
    assert result['functional_param'] == [.35] and job.functional == functional
    assert 'SCF did not converge' in report['trials'][0]['error']
    trial_inputs = [inp for name, inp in launcher if '_KTLC_' in name]
    assert len(trial_inputs) == 6
    assert all('1.020000000000' in inp and ' Opt' not in inp for inp in trial_inputs)
    assert '* xyz 1 2' in trial_inputs[1]
    for index in range(1, 4):
        assert f'%moinp "water_KTLC_{index:03d}.gbw"' in trial_inputs[2 * index - 1]
    inputs = dict(launcher)
    assert '1.020000000000' in inputs['water']
    for name in ('water', 'water_properties', 'water_VIP', 'water_TD', 'water_TDopt', 'water_Emission'):
        inp = inputs[name]
        mu = next(line.split()[1] for line in inp.splitlines() if line.strip().startswith('RangeSepMu'))
        assert float(mu) == .35
        if functional == 'KTLC-BLYP-BO':
            assert f'ExtParamXC "_omega" {mu}' in inp
        else:
            assert '! LC-PBE ' in inp
    assert ('NumGrad' in inputs['water_TDopt']) == (functional == 'KTLC-PBE-BO')
    assert Path('water/water.log').is_file()
    assert not list(Path('water').rglob('*_KTLC_*'))
    assert not list(Path('water').glob('ktlc-*'))
    assert {step['job'] for step in result['reuse_report']['steps']} == {
        'ktlc', *(name for name in inputs if '_KTLC_' not in name)}


def test_ktlc_reuses_saved_mu_and_only_runs_the_added_property(job, launcher, monkeypatch):
    selections = []

    def tune(*args):
        selections.append(args)
        return dict(state='converged', selected_mu=.35, error_ev=.005, valid_evaluations=3)

    monkeypatch.setattr(job, '_tune_koopmans', tune)
    job.functional = 'KTLC-PBE-BO'
    job.value = 'opt energy'
    initial = job.run_orca()
    assert initial['log'] == 'normal'
    assert not Path('water/.qcforever').exists()
    assert Path('water/water.pkl').is_file()
    Path('water/water_notes.log').write_text('user notes')

    job.value += ' uv'
    result = job.run_orca()
    assert result['log'] == 'normal'
    assert len(selections) == 1
    assert [name for name, _ in launcher] == ['water', 'water_TD']
    assert {s['job'] for s in result['reuse_report']['steps'] if s['action'] == 'reused'} == {'ktlc', 'water'}
    assert not Path('water/.qcforever').exists()
    assert Path('water/water_notes.log').read_text() == 'user notes'

    job.ion_multiplicities['vip'] = 4
    result = job.run_orca()
    assert result['log'] == 'normal'
    assert len(selections) == 2


def test_ktlc_preserves_successful_pickle_during_failed_extension(job, launcher, monkeypatch):
    monkeypatch.setattr(job, '_tune_koopmans', lambda *args: dict(
        state='converged', selected_mu=.35, error_ev=.005, valid_evaluations=3))
    job.functional = 'KTLC-PBE-BO'
    assert job.run_orca()['log'] == 'normal'
    path = Path('water/water.pkl')
    previous = path.read_bytes()
    original = Exe_Orca.exe_Orca

    def fail(name, *args):
        if name.endswith('_TD'):
            raise job_timeout.QCforeverTimeoutError('Stopped during UV')
        return original(name, *args)

    monkeypatch.setattr(Exe_Orca, 'exe_Orca', fail)
    job.value = 'energy uv'
    assert job.run_orca()['log'] == 'timeout'
    assert path.read_bytes() == previous
    assert Path('water/.qcforever/ktlc.json').is_file()

    monkeypatch.setattr(Exe_Orca, 'exe_Orca', original)
    monkeypatch.setattr(job, '_tune_koopmans', lambda *args: pytest.fail('μ was already selected'))
    assert job.run_orca()['log'] == 'normal'
    assert [name for name, _ in launcher] == ['water', 'water_TD']
    assert not Path('water/.qcforever').exists()


def test_ktlc_tunes_again_after_new_conformer_and_inherits_it(job, launcher, monkeypatch):
    from rdkit import Chem
    from qcforever.conformer_search import conformer_search
    from qcforever.util.calculation_cache import conformer_workflow

    search_calls, tuned = [], []

    @conformer_workflow
    def search(*args):
        search_calls.append(1)
        water = Chem.AddHs(Chem.MolFromSmiles('O'))
        geometry = Chem.Conformer(3)
        for index, row in enumerate([(0, 0, 0), (0, 0, 1.02), (.92, 0, -.24)]):
            geometry.SetAtomPosition(index, row)
        water.AddConformer(geometry)
        Chem.MolToMolFile(water, 'optimized_structures.sdf')
        return {'state': 'succeeded'}

    def tune(name, atoms, xyz, *args):
        tuned.append(xyz[1, 2])
        return dict(state='converged', selected_mu=.35, error_ev=.005, valid_evaluations=3)

    monkeypatch.setattr(conformer_search, 'run_conformer_search', search)
    monkeypatch.setattr(job, '_tune_koopmans', tune)
    job.functional = 'KTLC-PBE-BO'
    assert job.run_orca()['log'] == 'normal'
    job.value = 'optconf energy uv'
    assert job.run_orca()['log'] == 'normal'
    job.value = 'energy uv polar'
    result = job.run_orca()
    assert result['log'] == 'normal' and result['optconf']
    assert tuned == [.96, 1.02]
    assert search_calls == [1]
    assert [name for name, _ in launcher] == ['water', 'water', 'water_TD', 'water_polar']


def test_ktlc_can_verify_old_orca_mu_without_a_saved_vip_stage(job, launcher, monkeypatch):
    from qcforever.util.calculation_cache import CalculationCache

    job.functional = 'KTLC-PBE-BO'
    atoms, xyz, charge, mult = job._read_structure()
    old = CalculationCache('orca')
    old.prepare('water', job.in_file)
    with chdir('water'):
        job.make_input('water', atoms, xyz, charge, mult, optimize='normal', range_mu=.35)
        old.run('water', Path('water.inp').read_text(),
                lambda: Exe_Orca.exe_Orca('water'), job.executable)
    old.finish({'log': 'normal', 'functional_parameter_optimization': dict(
        state='converged', selected_mu=.35, error_ev=.005, valid_evaluations=3,
        trials=[{'mu': .35, 'vip_ev': 10.005, 'homo_ev': -10.0}])}, pickle_name='water.pkl')

    probes = []

    def probe(name, atoms, xyz, charge, mult, ion_mult, mu):
        probes.append((ion_mult, mu))
        return 10.005, -10.0

    monkeypatch.setattr(job, '_koopmans_trial', probe)
    monkeypatch.setattr(job, '_tune_koopmans', lambda *args: pytest.fail('Selected μ was validated'))
    job.value = 'opt energy uv'
    result = job.run_orca()
    assert result['log'] == 'normal'
    assert probes == [(2, .35)]
    assert [name for name, _ in launcher] == ['water', 'water_TD']
    assert result['functional_param'] == [.35]


def test_orca_retries_with_default_guess_when_gbw_read_fails(job, launcher, monkeypatch):
    launch = Exe_Orca.exe_Orca

    def reject_guess(name, *args):
        status = launch(name, *args)
        if name == 'water_VIP' and '%moinp' in Path(name + '.inp').read_text():
            Path(name + '.log').write_text('ORCA finished by error termination in GUESS\n')
            raise Exe_Orca.OrcaExecutionError(name, 1, name + '.log', 'orbital guess rejected')
        return status

    monkeypatch.setattr(Exe_Orca, 'exe_Orca', reject_guess)
    job.value = 'vip'
    result = job.run_orca()
    assert result['log'] == 'normal', result
    warm, cold = [inp for name, inp in launcher if name == 'water_VIP']
    assert '%moinp "water.gbw"' in warm and '%moinp' not in cold
    assert '* xyz 1 2' in warm and '* xyz 1 2' in cold
    assert 'error termination in GUESS' in Path('water/water_VIP.moread.log').read_text()
    assert Path('water/water.gbw').read_text() == 'checkpoint'
    steps = [step for step in result['reuse_report']['steps'] if step['job'] == 'water_VIP']
    assert [step['action'] for step in steps] == ['failed', 'executed']
    assert steps[0]['key'] != steps[1]['key']


@pytest.mark.parametrize('error,expected', [
    (FileNotFoundError('ORCA unavailable'), 'failed'),
    (job_timeout.QCforeverTimeoutError('Trial timed out'), 'timeout'),
])
def test_ktlc_cleans_trial_files_and_preserves_failure_status(job, monkeypatch, error, expected):
    def fail(name, *_):
        Path(name + '.log').write_text('partial output')
        Path(name + '.gbw').write_text('temporary checkpoint')
        raise error

    monkeypatch.setattr(Exe_Orca, 'exe_Orca', fail)
    job.functional = 'KTLC-PBE-BO'
    job.pklsave = True
    result = job.run_orca()
    assert result['log'] == ('error' if expected == 'failed' else 'timeout')
    report = result['functional_parameter_optimization']
    assert report['state'] == expected and report['selected_mu'] is None
    assert 'logfile' not in result
    assert not list(Path('water').rglob('*_KTLC_*'))
    assert not list(Path('water').glob('ktlc-*'))
    with Path('water/water.pkl').open('rb') as stream:
        assert pickle.load(stream)['functional_parameter_optimization'] == report


def test_existing_work_is_preserved(job, launcher):
    Path('water').mkdir()
    marker = Path('water/important.txt')
    marker.write_text('keep')
    result = job.run_orca()
    assert result['log'] == 'normal'
    assert marker.read_text() == 'keep'
    assert not Path('water/.qcforever').exists()
    assert len(launcher) == 1


def test_absolute_input_and_current_directory_are_preserved(job, launcher, tmp_path):
    elsewhere = tmp_path / 'elsewhere'
    elsewhere.mkdir()
    os.chdir(elsewhere)
    assert job.run_orca()['log'] == 'normal'
    assert Path.cwd() == elsewhere
    assert (tmp_path / 'water.xyz').is_file()


def test_restart_false_drops_gbw_but_retains_geometry(job, launcher):
    job.restart = False
    assert job.run_orca()['log'] == 'normal'
    assert Path('water/water.xyz').exists()
    assert not Path('water/water.gbw').exists()


def test_inconsistent_electronic_state_is_rejected(job, launcher):
    job.SpecSpinMulti = 2
    result = job.run_orca()
    assert result['log'] == 'error'
    assert 'electron count' in result['error']
    assert launcher == []


def test_reference_spectrum_paths_are_resolved_before_chdir(job, launcher):
    Path('ir.dat').write_text('2016.09 2.73\n3609.91 69.41\n3834.45 53.48\n')
    Path('raman.dat').write_text('2016.09 9.732553\n3609.91 38.934224\n3834.45 19.478787\n')
    Path('nmr.dat').write_text('-.199 1\n-.200 1\n')
    Path('uv.dat').write_text('121.7 .001524730\n105.1 0\n88.3 .069604279\n')
    job.value = 'uv=uv.dat freq=ir.dat,raman.dat,nmr.dat'
    job.nmr_reference = {'H': 31.9}
    result = job.run_orca()
    assert result['log'] == 'normal', result
    assert result['Similarity/Dissimilarity'][0] == pytest.approx(1)
    assert result['Wasserstein_distance'][0] == pytest.approx(0)
    for kind in ('IR', 'Raman', 'NMR'):
        assert result['Spectrum_similarity'][kind]['similarity'] == pytest.approx(1)


def test_automatic_tms_reference_uses_same_calculation_settings(job, launcher, monkeypatch):
    original_launch = Exe_Orca.exe_Orca

    def launch(name, *args):
        original_launch(name, *args)
        if name.endswith('_TMS'):
            Path(f'{name}.log').write_text((FIXTURES / 'water.txt').read_text() +
                '\nCHEMICAL SHIELDING SUMMARY (ppm)\n'
                '0 Si 330.0 1.0\n1 C 185.0 1.0\n2 H 31.9 1.0\n')

    monkeypatch.setattr(Exe_Orca, 'exe_Orca', launch)
    job.value = 'nmr'
    result = job.run_orca()
    assert result['log'] == 'normal', result
    assert result['nmr_reference']['H'] == 31.9
    tms_input = dict(launcher)['water_TMS']
    assert 'LibXC(B3LYP/G) STO-3G' in tms_input
    assert '* xyz 0 1' in tms_input
    assert 'TightOpt' in tms_input


def test_normal_exit_without_energy_is_not_success(job, tmp_path):
    job.executable = executable(tmp_path, 'print("****ORCA TERMINATED NORMALLY****")\n')
    result = job.run_orca()
    assert result['log'] == 'error'
    assert 'FINAL SINGLE POINT ENERGY' in result['error']


def executable(tmp_path, body):
    program = tmp_path / 'fake-orca'
    program.write_text(f'#!{sys.executable}\n' + body)
    program.chmod(0o755)
    return str(program)


@pytest.mark.parametrize('exit_code', [0, 9])
def test_launcher_detects_nonzero_exit_and_missing_success(job, tmp_path, exit_code):
    job.executable = executable(tmp_path, f'print("SCF failed", flush=True)\nraise SystemExit({exit_code})\n')
    result = job.run_orca()
    assert result['log'] == 'error'
    assert result['returncode'] == exit_code
    assert 'SCF failed' in result['error']
    assert Path(result['logfile']).read_text().strip() == 'SCF failed'


@pytest.mark.parametrize('limit', ['timejob', 'timexe'])
def test_timeout_retains_partial_log_and_restores_directory(job, tmp_path, limit):
    job.executable = executable(tmp_path, 'import time\nprint("started", flush=True)\ntime.sleep(10)\n')
    setattr(job, limit, 0.5)
    original = Path.cwd()
    result = job.run_orca()
    assert result['log'] == 'timeout'
    assert Path.cwd() == original
    assert Path(result['logfile']).exists()
    assert Path('water/water.inp').exists()


def test_cleanup_keeps_conformer_histories(tmp_path):
    (tmp_path / 'conformer_search').mkdir()
    (tmp_path / 'conformer_search' / 'history.json').write_text('{}')
    (tmp_path / 'optimized_structures.sdf').touch()
    (tmp_path / 'run.hess').touch()
    (tmp_path / 'run.scratch').touch()
    job_cleanup.cleanup_orca(tmp_path, preserve_conformers=True)
    assert (tmp_path / 'conformer_search' / 'history.json').exists()
    assert (tmp_path / 'optimized_structures.sdf').exists()
    assert (tmp_path / 'run.hess').exists()
    assert not (tmp_path / 'run.scratch').exists()


@pytest.mark.skipif(not os.environ.get('QCFOREVER_TEST_ORCA') or not shutil.which('orca'),
                    reason='Set QCFOREVER_TEST_ORCA=1 to run installed ORCA')
def test_real_orca_energy_uv_and_ion(job):
    job.value = 'energy homolumo dipole cden polar nmr uv vip'
    job.nmr_reference = {'H': 31.9}
    job.nstates = 3
    job.timejob = 120
    result = job.run_orca()
    assert result['log'] == 'normal', result
    assert result['energy'][0] < -70
    assert 5 < result['vip'][0] < 20
    assert len(result['uv'][0]) == 3
    assert len(result['cden'][0]) == 3
    assert result['polar_iso'] > 0
    assert len(result['nmr'][0]) == 3


def test_fukui_reuses_vertical_jobs(job, launcher):
    job.value = 'vip cden=(fukui) vea'
    result = job.run_orca()
    assert result['log'] == 'normal', result
    assert [name for name, _ in launcher] == ['water', 'water_VIP', 'water_VEA']
    assert '* xyz 1 2' in launcher[1][1]
    assert '* xyz -1 2' in launcher[2][1]
    assert result['fukui']['atoms'] == ['O', 'H', 'H']
    # The launcher uses the cation excerpt for both ion states.
    assert result['fukui']['f_minus'] == pytest.approx([0.452951, 0.27352, 0.273529])
    assert result['fukui']['f_plus'] == pytest.approx([-0.452951, -0.27352, -0.273529])
