"""Keep ground- and excited-state optimization controls independent."""

from pathlib import Path
import re

import pytest

from qcforever.conformer_search.settings import calculation_tokens, parse_conformer_options
from qcforever.util.calculation_options import parse_excited_optimization, parse_uv, excited_options
from qcforever.util import calculation_cache, check_resource
from qcforever.util.imaginary_modes import StationaryPoint
from qcforever.gaussian_run import GaussianRunPack, Exe_Gaussian, chk2fchk
from qcforever.gaussian_run.parse_log import parse_log
from qcforever.gamess_run import GamessRunPack
from qcforever.orca_run import OrcaRunPack


NAC_LOG = """ NAtoms=    3 NActive=    3
 -------------------------------------------------------------------
 Center     Atomic                Nonadiabatic Coup. (Bohr^-1)
 Number     Number              X              Y              Z
 -------------------------------------------------------------------
      1        8          -3.000000000D-01  0.000000000    0.100000000
      2        1           0.100000000     0.000000000    0.000000000
      3        1           0.200000000     0.000000000   -0.100000000
 -------------------------------------------------------------------
 Cartesian Nonad. Coup.:  Max     0.300000000 RMS     0.133333333
"""


def test_gaussian_nac_vector_comes_from_last_table():
    previous = NAC_LOG.replace('-3.000000000D-01', '3.000000000D-01')
    assert parse_log.Extract_NAC_vector((previous + NAC_LOG).splitlines()) == [
        [-.3, 0., .1], [.1, 0., 0.], [.2, 0., -.1],
    ]


def test_gaussian_nac_cache_requires_a_complete_vector():
    route = '#rb3lyp/sto-3g TD(NStates=5,Singlet,root=1,NAC)'
    log = NAC_LOG + ' Normal termination of Gaussian 16\n'
    assert calculation_cache.successful('gaussian', route, log)
    incomplete = log.replace('      3        1           0.200000000     0.000000000   -0.100000000\n', '')
    assert not calculation_cache.successful('gaussian', route, incomplete)


@pytest.mark.parametrize('token,state,fc', [
    ('fluor', 1, ''), ('fluor=3', 3, ''), ('fluor=-1', -1, ''),
    ('fluor=(FC=calcFC, state=2)', 2, 'CalcFC'),
    ('FLUOR=( STATE = 3 , fc = CALCALL )', 3, 'CalcAll'),
    ('fluor=(state=2)', 2, ''), ('fluor=()', 1, ''),
    ('fluor=(FC=none)', 1, ''), ('fluor=(FC=default)', 1, ''),
    ('fluor=(FC=RecalcFC=5, state=2)', 2, 'RecalcFC=5'),
    ('tadf=(FC=ReadFC,state=2)', 2, 'ReadFC'),
])
def test_excited_group_parser(token,state,fc):
    assert parse_excited_optimization(token)=={'state':state,'fc':fc}


@pytest.mark.parametrize('backend', ['gaussian', 'orca'])
def test_fluor_group_parses_nac_flag(backend):
    assert parse_excited_optimization('fluor=(FC=calcall, state=2, NAC)', backend) == {
        'state': 2, 'fc': 'CalcAll', 'nac': True,
    }


@pytest.mark.parametrize('backend', ['gaussian', 'orca', 'gamess'])
def test_fluor_group_parses_frequency_flag(backend):
    assert parse_excited_optimization('fluor=(FC=calcall, state=2, FREQ)', backend) == {
        'state': 2, 'fc': 'CalcAll', 'freq': True,
    }


@pytest.mark.parametrize('option', ['fluor=(freq=true)', 'fluor=(freq,freq)', 'tadf=(freq)'])
def test_bare_frequency_flag_is_specific_to_fluor(option):
    with pytest.raises(ValueError, match='freq'):
        parse_excited_optimization(option)


@pytest.mark.parametrize('backend', ['gaussian', 'orca', 'gamess'])
def test_fluor_group_accepts_stable(backend):
    assert parse_excited_optimization('fluor=(state=2,stable)', backend) == {
        'state': 2, 'fc': '', 'stable': True,
    }


@pytest.mark.parametrize('option, expected', [
    ('uv', ('', False)), ('uv=spectrum.dat', ('spectrum.dat', False)),
    ('UV=(NAC)', ('', True)), ('uv = (ref=UV Spectrum.dat, NAC)', ('UV Spectrum.dat', True)),
])
def test_uv_group_accepts_reference_and_nac(option, expected):
    token, = calculation_tokens(option)
    assert parse_uv(token) == expected


@pytest.mark.parametrize('token, backend', [
    ('fluor=(nac, nac)', 'gaussian'),
    ('fluor=(nac=true)', 'gaussian'),
    ('tadf=(nac)', 'gaussian'),
    ('fluor=(nac)', 'gamess'),
])
def test_nac_flag_requires_valid_fluor_group(token, backend):
    with pytest.raises(ValueError, match='nac'):
        parse_excited_optimization(token, backend)


@pytest.mark.parametrize('token', [
    'fluor=', 'fluor=0', 'fluor=-2', 'fluor=1.5', 'fluor=(state=1 2)',
    'fluor=(FC=)', 'fluor=(state=)', 'fluor=(state=1,state=2)',
    'fluor=(FC=CalcFC,fc=CalcAll)', 'fluor=(method=CalcFC)',
    'fluor=(FC=bad)', 'fluor=(FC=RecalcFC=0)', 'fluor=(FC=CalcFC,)', 'tadf=-1',
])
def test_invalid_state_settings_are_rejected(token):
    with pytest.raises(ValueError):
        parse_excited_optimization(token)


@pytest.mark.parametrize('text', ['fluor=(state=1', 'fluor=(FC=CalcFC,state=1))',
                                 'fluor=(state=1)energy'])
def test_malformed_groups_are_rejected(text):
    with pytest.raises(ValueError):
        calculation_tokens(text)


def test_property_and_conformer_groups_coexist_without_altering_paths():
    text='optconf=(conf_gen=low, conf_relax=xtb) opt=(CalcAll, Tight) fluor=(FC=CalcFC, state=2) uv=/tmp/a(b).dat freq=IR.dat,Raman.dat'
    tokens=calculation_tokens(text)
    assert tokens==['optconf=xtb','opt=(CalcAll, Tight)','fluor=(FC=CalcFC, state=2)',
                    'uv=/tmp/a(b).dat','freq=IR.dat,Raman.dat']
    assert parse_conformer_options(text).profile=='low'


def test_duplicate_excited_groups_are_rejected():
    with pytest.raises(ValueError,match='fluor only once'):
        excited_options(['fluor=1','fluor=(state=2)'])


@pytest.fixture
def gaussian_workflow(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(check_resource,'respec_cores',lambda value:value)
    monkeypatch.setattr(check_resource,'respec_memory',lambda **kwargs:'1GB')
    Path('water.xyz').write_text('3\n0 1\nO 0 0 0\nH 0 0 .96\nH .92 0 -.24\n')
    calls=[]
    uv_roots, nac_spin = [1, 2, 3], 0.0
    def launch(name,*args):
        route = Path(name+'.com').read_text()
        calls.append((name,route))
        log = NAC_LOG if ',NAC' in route else ''
        if ',NAC,Read)' in route:
            root = re.search(r'root=(\d+),NAC,Read', route)[1]
            log += f' Excited State  {root}:  ?Spin  4.0 eV  310.0 nm  f=0.0  <S**2>={nac_spin}\n'
        if 'TD(' in route and 'Opt=' in route:
            keywords = route[route.index('#'):].split('\n\n', 1)[0]
            log += (f' -----\n {keywords}\n -----\n'
                    ' Optimization completed.\n -- Stationary point found.\n')
        if 'TD(' in route and ('Freq NoSymm' in route or 'Opt=(CalcAll' in route):
            log += (' Harmonic frequencies\n Frequencies -- 1250.0\n IR Inten    -- 3.0\n'
                    ' Atom AN X Y Z\n 1 8 0.3 0.0 0.0\n 2 1 -0.3 0.0 0.0\n 3 1 0.0 0.0 0.0\n'
                    ' Sum of electronic and zero-point Energies= -74.0\n'
                    ' Sum of electronic and thermal Energies= -74.0\n'
                    ' Sum of electronic and thermal Enthalpies= -74.0\n'
                    ' Sum of electronic and thermal Free Energies= -74.0\n'
                    ' KCal/Mol\n Total 1.0 2.0 3.0\n')
        Path(name+'.log').write_text(log + 'Normal termination of Gaussian 16\n')
        Path(name+'.chk').write_text(name)
        return 'normal'
    monkeypatch.setattr(Exe_Gaussian,'exe_Gaussian',launch)
    monkeypatch.setattr(chk2fchk,'Get_chklist',lambda *args, **kwargs:None)
    extract_values = GaussianRunPack.GaussianDFTRun.Extract_values
    def extract(self,name,options,*args):
        if 'nac' in options:
            return extract_values(self, name, options, *args)
        if 'fluor' in options:
            return {'MinEtarget':-74.0,'fluor':[[400],[.1]]}
        if 'tadf' in options:
            return {'T_Min':-74.1}
        return {'Energy':[-75.0,0.0], 'uv':[[250,200,150],[.1,.3,.05]],
                'state_index':[uv_roots, []], 'uv_reference': self._uv_reference_path}
    monkeypatch.setattr(GaussianRunPack.GaussianDFTRun,'Extract_values',extract)
    def run(options, *, with_result=False, roots=(1, 2, 3), spin=0.0, multiplicity=1, ok=True):
        nonlocal uv_roots, nac_spin
        uv_roots, nac_spin = list(roots), spin
        calls.clear()
        job=GaussianRunPack.GaussianDFTRun('B3LYP','STO-3G',1,options,'water.xyz')
        if multiplicity != 1:
            job.SpecSpinMulti, job.SpecTotalCharge = multiplicity, 1
        result=job.run_gaussian()
        assert (result['log'] == 'normal') == ok, result
        return (calls.copy(), result) if with_result else calls.copy()
    return run


@pytest.mark.parametrize('excited', ['fluor', 'fluor=2', 'tadf'])
def test_ground_calcall_never_leaks_to_excited_states(gaussian_workflow,excited):
    calls=gaussian_workflow('opt=calcall energy '+excited)
    assert 'opt=(calcall,' in calls[0][1].lower()
    assert all('calcall' not in text.lower() for _,text in calls[1:])


@pytest.mark.parametrize('option,native', [
    ('opt=(FC=calcfc, tight)', 'CalcFC, tight'),
    ('opt=(calcfc, tight)', 'calcfc, tight'),
    ('opt=calcfc', 'calcfc'),
    ('opt=(tight, FC = recalcfc = 5, MaxStep=10)', 'tight, RecalcFC=5, MaxStep=10'),
    ('opt=(FC=default, tight)', 'tight'),
])
def test_gaussian_ground_fc_and_native_options(gaussian_workflow, option, native):
    ground, excited = gaussian_workflow(option + ' fluor=(FC=CalcAll)')
    assert f'Opt=({native}, MaxCycles=100)' in ground[1]
    assert 'Opt=(CalcAll, MaxCycles=100)' in excited[1]


def test_gaussian_grouped_calcall_reuses_optimization_frequencies(gaussian_workflow):
    ground, = gaussian_workflow('opt=(FC=calcall, tight) freq')
    assert 'Opt=(CalcAll, tight, MaxCycles=100)' in ground[1]
    assert 'Freq=' not in ground[1]


@pytest.mark.parametrize('fc', ['CalcFC', 'CalcAll'])
def test_gaussian_fluor_frequency_preserves_excited_state(gaussian_workflow, fc):
    calls, result = gaussian_workflow(f'fluor=(state=2,FC={fc},freq,nac)', with_result=True)
    inputs = dict(calls)
    assert 'root=2' in inputs['water_State2_1_0']
    assert 'root=2' in inputs['water_State2_1_0_nac']
    if fc == 'CalcFC':
        route = inputs['water_State2_1_0_freq']
        assert '%Oldchk=water_State2_1_0.chk' in route
        assert 'root=2,Read' in route and 'Geom=AllCheck Guess=Read' in route
    else:
        assert 'water_State2_1_0_freq' not in inputs
    assert 'freq' not in result and result['fluor_freq']['freq'] == [1250.0]
    assert result['fluor_freq']['root'] == 2


@pytest.mark.parametrize('frequency', [150., -150.])
def test_gaussian_fluor_stable_controls_the_nac_source(gaussian_workflow, monkeypatch, frequency):
    def search(self, name, charge, mult, target, states):
        accepted = f'{name}_stable_1_minus'
        assert target == 2
        Path(accepted + '.log').write_text(' Optimization completed.\n')
        Path(accepted + '.chk').touch()
        return StationaryPoint(accepted, [], [], -74., [frequency], [], {
            'freq': [frequency], 'root': 2, 'logfile': accepted + '_freq.log',
        })

    monkeypatch.setattr(GaussianRunPack.GaussianDFTRun, '_stable_fluor', search)
    success = frequency > 0
    calls, result = gaussian_workflow('fluor=(state=2,stable,nac)', with_result=True, ok=success)
    assert result['fluor_stable'] is success and result['fluor_freq']['freq'] == [frequency]
    nac = [route for _, route in calls if ',NAC)' in route]
    if success:
        assert len(nac) == 1 and '%Oldchk=water_State2_1_0_stable_1_minus.chk' in nac[0]
    else:
        assert not nac


def test_force_constants_and_roots_are_independent_for_ground_singlet_and_triplet(gaussian_workflow):
    calls=gaussian_workflow('opt=calcall energy fluor=(FC=CalcFC, state=2) tadf=(state=1, FC=ReadFC)')
    assert len(calls)==3
    ground,singlet,triplet=calls
    assert 'opt=(calcall,' in ground[1].lower()
    assert '_State2_1_0' in singlet[0] and 'Opt=(CalcFC,' in singlet[1]
    assert '_State1_3_0' in triplet[0] and 'Opt=(ReadFC,' in triplet[1]
    assert 'root=2' in singlet[1] and 'root=1' in triplet[1]
    assert 'calcall' not in (singlet[1]+triplet[1]).lower()
    assert 'CalcFC' not in ground[1] and 'ReadFC' not in ground[1]


def test_tadf_group_only_applies_fc_to_triplet_and_keeps_implicit_s1_default(gaussian_workflow):
    calls=gaussian_workflow('opt=calcall energy tadf=(FC=CalcFC,state=2)')
    assert '_State1_1_0' in calls[1][0]
    assert 'CalcFC' not in calls[1][1] and 'calcall' not in calls[1][1].lower()
    assert '_State2_3_0' in calls[2][0] and 'Opt=(CalcFC,' in calls[2][1]


def test_fc_without_ground_opt_and_out_of_order_tadf_fluor(gaussian_workflow):
    calls=gaussian_workflow('tadf=(FC=CalcAll,state=1) energy fluor=(state=3,FC=CalcFC)')
    assert not re.search(r'\bOpt=',calls[0][1],re.I)
    assert '_State3_1_0' in calls[1][0] and 'Opt=(CalcFC,' in calls[1][1]
    assert '_State1_3_0' in calls[2][0] and 'Opt=(CalcAll,' in calls[2][1]


@pytest.mark.parametrize('options, fc', [
    ('nac opt=calcall fluor=(FC=CalcFC,state=2) tadf', 'CalcFC'),
    ('opt=calcfc fluor=(FC=calcall, state=2, nac) tadf', 'CalcAll'),
    ('fluor=(FC=calcall, state=-1, NAC) nac tadf', 'CalcAll'),
])
def test_nac_uses_fluor_checkpoint_in_separate_job(gaussian_workflow, options, fc):
    ground, fluor, triplet, nac = gaussian_workflow(options)
    assert all(',NAC)' not in route for _, route in (ground, fluor, triplet))
    assert fluor[0] == 'water_State2_1_0' and f'Opt=({fc},' in fluor[1]
    assert nac[0] == fluor[0] + '_nac'
    assert f'%Oldchk={fluor[0]}.chk' in nac[1]
    assert f'%chk={nac[0]}.chk' in nac[1]
    assert 'TD(NStates=20,Singlet,root=2,NAC)' in nac[1]
    assert 'Geom=AllCheck Guess=Read' in nac[1]
    assert '--Link1--' not in nac[1] and 'Opt=' not in nac[1]


def test_nac_without_fluor_uses_ground_checkpoint(gaussian_workflow):
    ground, nac = gaussian_workflow('nac')
    assert ground[0] == 'water_State0_1_0'
    assert 'Opt=' not in ground[1]
    assert nac[0] == 'water_State0_1_0_nac'
    assert '%Oldchk=water_State0_1_0.chk' in nac[1]
    assert 'Geom=AllCheck Guess=Read' in nac[1]
    assert 'TD(NStates=20,Singlet,root=1,NAC)' in nac[1]


def test_opt_nac_points_to_uv_group(gaussian_workflow):
    with pytest.raises(ValueError, match=r'opt uv=\(nac\)'):
        gaussian_workflow('opt nac')


def test_uv_nac_uses_spin_selected_root_and_retains_reference(gaussian_workflow):
    calls, result = gaussian_workflow('opt uv=(nac, ref=uv spectrum.dat)', with_result=True,
                                      roots=[2, 4], spin=.75, multiplicity=2)
    ground, nac = calls
    assert 'Opt=' in ground[1] and 'TD(NStates=20,root=1)' in ground[1]
    assert '#ub3lyp' in nac[1] and 'TD(NStates=20,root=2,NAC,Read)' in nac[1]
    assert '%Oldchk=water_State0_2_1.chk' in nac[1]
    assert result['NAC_info'] == {'root': 2, 'spin_squared': .75, 'multiplicity': 2}
    assert result['uv_reference'] == str(Path('uv spectrum.dat').resolve())
    assert result['NAC_vector'][0] == [-.3, 0., .1]


@pytest.mark.parametrize('roots, spin, launched', [([], .75, False), ([2], 3.75, True)])
def test_uv_nac_rejects_missing_or_wrong_spin_root(gaussian_workflow, roots, spin, launched):
    calls, result = gaussian_workflow('opt uv=(nac)', with_result=True, roots=roots, spin=spin,
                                      multiplicity=2, ok=False)
    assert len(calls) == 1 + launched
    assert 'NAC_vector' not in result and 'NAC_error' in result


def test_uv_and_fluorescence_nac_keep_separate_results(gaussian_workflow):
    calls, result = gaussian_workflow('uv=(nac) fluor=(state=2,nac)', with_result=True)
    assert [name for name, _ in calls] == [
        'water_State0_1_0', 'water_State0_1_0_nac', 'water_State2_1_0', 'water_State2_1_0_nac',
    ]
    assert result['uv_nac']['NAC_info']['root'] == 1 and len(result['NAC_vector']) == 3


@pytest.fixture
def gaussian_dipole(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(check_resource, 'respec_cores', lambda value: value)
    monkeypatch.setattr(check_resource, 'respec_memory', lambda **kwargs: '1GB')
    Path('water.xyz').write_text('3\n0 1\nO 0 0 0\nH 0 0 .96\nH .92 0 -.24\n')
    calls = []
    invalid_density = set()

    def launch(name, *args):
        route = Path(name + '.com').read_text()
        calls.append((name, route))
        log = 'Population analysis using the SCF Density.\n'
        log += 'Dipole moment (field-independent basis, Debye):\n X=1.0 Y=0.0 Z=0.0 Tot=1.0\n'
        if 'Opt=' in route:
            log += ' Optimization completed.\n'
        if ',NAC)' in route:
            log += NAC_LOG
        if 'Density=Current' in route and name not in invalid_density:
            root = int(re.search(r'root=(\d+)', route)[1])
            log += (f' Excited State   {root}: Singlet-A\n'
                    ' This state for optimization and/or second-order correction.\n'
                    'Population analysis using the CI density.\n'
                    'Dipole moment (field-independent basis, Debye):\n X=2.0 Y=0.0 Z=0.0 Tot=2.0\n'
                    'Population analysis using the SCF Density.\n'
                    'Dipole moment (field-independent basis, Debye):\n X=1.0 Y=0.0 Z=0.0 Tot=1.0\n')
        Path(name + '.log').write_text(log + 'Normal termination of Gaussian 16\n')
        Path(name + '.chk').write_text(f'checkpoint for {name}')
        return 'normal'

    def format_checkpoints(remove, *, keep=None):
        for path in Path.cwd().glob('*.chk'):
            path.with_suffix('.fchk').write_text(path.read_text())
            if remove and path.name != keep:
                path.unlink()

    def from_fchk(source, destination):
        Path(destination).write_bytes(Path(source).read_bytes())

    def restore_checkpoint(name):
        from_fchk(name + '.fchk', name + '.chk')
        return 0, 1

    monkeypatch.setattr(Exe_Gaussian, '_exe_Gaussian', launch)
    monkeypatch.setattr(chk2fchk, 'Get_chklist', format_checkpoints)
    monkeypatch.setattr(GaussianRunPack.gaussian_run.fchk2chk, 'convert', from_fchk)
    monkeypatch.setattr(GaussianRunPack.gaussian_run.fchk2chk, 'Get_fchk', restore_checkpoint)
    extract_values = GaussianRunPack.GaussianDFTRun.Extract_values
    def extract(self, name, options, *args):
        if 'nac' in options:
            return extract_values(self, name, options, *args)
        return {'state_index': [[1, 2], []], 'fluor': [[400], [.1]]}

    monkeypatch.setattr(GaussianRunPack.GaussianDFTRun, 'Extract_values', extract)

    def run(options, solvent=None, filename='water.xyz'):
        job = GaussianRunPack.GaussianDFTRun('B3LYP', 'STO-3G', 1, options, filename,
                                             solvent=solvent, pklsave=True)
        return job.run_gaussian()

    return run, calls, invalid_density


def test_nac_alone_reads_supplied_formatted_checkpoint(gaussian_dipole):
    run, calls, _ = gaussian_dipole
    checkpoint = Path('Molecule_State1_1_2.fchk')
    original = 'Charge     I   2\nMultiplicity      I   1\n'
    checkpoint.write_text(original)
    result = run('nac', filename=checkpoint)
    assert result['log'] == 'normal' and result['NAC'] == [.3, .133333333]
    assert result['NAC_vector'] == [[-.3, 0., .1], [.1, 0., 0.], [.2, 0., -.1]]
    (name, route), = calls
    assert name == 'Molecule_State1_1_2_nac'
    assert '%Oldchk=Molecule_State1_1_2.chk' in route
    assert 'Geom=AllCheck Guess=Read' in route
    assert checkpoint.read_text() == original


def test_excited_dipole_at_saved_input_retries_missing_relaxed_density(gaussian_dipole):
    run, calls, invalid_density = gaussian_dipole
    option = 'dipole=(state=1, geom=input)'
    invalid_density.add('water_Dipole_input_S1')
    first = run(option)
    assert first['log_1'] == 'error'
    assert 'CI density' in first['error_1']
    assert 'excited_dipole' not in first
    assert first['reuse_report']['failed'] == 1
    invalid_density.clear()
    result = run(option)
    assert result['log'] == 'normal'
    assert result['reuse_report']['reused'] == 1
    assert result['excited_dipole']['ground'] == [1, 0, 0, 1]
    assert result['excited_dipole']['excited'] == [2, 0, 0, 2]
    assert result['excited_dipole']['solvent_response'] == 'vacuum'
    assert len(calls) == 3
    assert all('H       0.92000' in route and 'Opt=' not in route for _, route in calls)
    assert 'TD(NStates=5,Singlet,root=1)' in calls[1][1]


def test_excited_dipole_reuses_supplied_formatted_checkpoint(gaussian_dipole):
    import pickle

    run, calls, _ = gaussian_dipole
    checkpoint = Path('water.fchk')
    checkpoint.write_text('Charge     I   1\nMultiplicity      I   1\n')
    result = run('dipole=(state=1)', filename=checkpoint)
    assert result['log'] == 'normal', result
    assert len(calls) == 2
    for _, route in calls:
        assert '%Oldchk=water_Dipole_input_seed.chk' in route
        assert 'Geom=CheckPoint Guess=Read' in route
        assert re.search(r'^\s*1[ \t]+1[ \t]*$', route, re.M)
    assert pickle.loads(Path('water/water.pkl').read_bytes())['excited_dipole'] == result['excited_dipole']
    assert checkpoint.is_file() and not Path('water/water_Dipole_input_seed.chk').exists()


def test_excited_dipole_adds_independent_equilibrium_stages_after_fluor(gaussian_dipole):
    run, calls, _ = gaussian_dipole
    base = run('fluor=2 nac', solvent='Water')
    before = len(calls)
    result = run('dipole=(state=2, geom=fluor) fluor=2 nac', solvent='Water')
    assert result['log'] == 'normal', result
    assert result['fluor'] == base['fluor'] and result['NAC'] == base['NAC']
    assert result['reuse_report']['reused'] == base['reuse_report']['executed']
    assert all('Density=Current' not in route and 'EqSolv' not in route for _, route in calls[:before])
    ground, excited = [route for _, route in calls[before:]]
    assert 'Density=SCF' in ground
    assert 'Density=Current' in excited
    assert 'TD(NStates=6,Singlet,root=2,EqSolv)' in excited
    for route in (ground, excited):
        assert '%Oldchk=water_State2_1_0.chk' in route
        assert 'Geom=CheckPoint Guess=Read' in route
        assert 'SCRF=(PCM, solvent=Water)' in route
        assert 'Opt=' not in route
    assert result['excited_dipole']['geometry'] == 'fluor'
    assert result['excited_dipole']['solvent_response'] == 'equilibrium'


@pytest.mark.parametrize('options', [
    'dipole=(state=0, geom=input)', 'dipole=(state=1, geom=opt)',
    'dipole=(state=1, geom=input) dipole=(state=2, geom=input)',
    'dipole=(state=1, geom=fluor)', 'fluor=2 dipole=(state=1, geom=fluor)',
])
def test_invalid_excited_dipole_options_fail_before_running(gaussian_dipole, options):
    run, calls, _ = gaussian_dipole
    with pytest.raises(ValueError):
        run(options)
    assert not calls


@pytest.mark.parametrize('option', ['fluor=-1', 'fluor=(state=-1)',
                                  'fluor=(FC=CalcFC,state=-1)'])
def test_legacy_auto_state_selection_is_preserved(gaussian_workflow, option):
    calls=gaussian_workflow('opt=calcall ' + option)
    assert '_State2_1_0' in calls[1][0]
    assert 'calcall' not in calls[1][1].lower()
    assert ('Opt=(CalcFC,' in calls[1][1]) == ('FC=CalcFC' in option)


def test_changing_only_excited_fc_keeps_ground_recipe_identical(gaussian_workflow):
    first=gaussian_workflow('opt=calcall energy fluor=(FC=CalcFC,state=1)')
    second=gaussian_workflow('opt=calcall energy fluor=(FC=CalcAll,state=1)')
    assert first[0][1]==second[0][1]
    assert first[1][1]!=second[1][1]


def test_equal_signs_in_fc_values_and_ground_options_are_preserved(gaussian_workflow):
    calls=gaussian_workflow('opt=RecalcFC=5 fluor=(state=2,FC=RecalcFC=3)')
    assert 'Opt=(RecalcFC=5,' in calls[0][1]
    assert 'Opt=(RecalcFC=3,' in calls[1][1]


@pytest.mark.parametrize('backend',['orca','gamess'])
def test_other_backends_accept_portable_fc_and_reject_gaussian_rcfc(backend):
    assert parse_excited_optimization('fluor=(state=2)',backend)=={'state':2,'fc':''}
    assert parse_excited_optimization('fluor=(FC=CalcFC,state=2)',backend)=={'state':2,'fc':'CalcFC'}
    with pytest.raises(ValueError,match='RCFC'):
        parse_excited_optimization('fluor=(FC=RCFC,state=2)',backend)


def test_orca_real_parser_accepts_grouped_state(tmp_path,monkeypatch):
    monkeypatch.setattr(check_resource,'respec_cores',lambda value:value)
    job=OrcaRunPack.OrcaDFTRun('B3LYP','STO-3G',1,'opt=tight fluor=(state=2)',tmp_path/'water.xyz')
    assert job._options()['fluor']==2


def test_gamess_workflow_parses_legacy_and_grouped_root(tmp_path,monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(check_resource,'respec_cores',lambda value:value)
    monkeypatch.setattr(check_resource,'respec_memory',lambda **kwargs:'1GB')
    Path('water.xyz').write_text('3\n0 1\nO 0 0 0\nH 0 0 .96\nH .92 0 -.24\n')
    calls=[]
    def stop(run_type,charge,mult,filename,*args,**kwargs):
        calls.append((run_type,kwargs.get('target')))
        if kwargs.get('target') is not None:
            raise RuntimeError('input inspected')
    for option in ('fluor=2','fluor=(state=2)'):
        job=GamessRunPack.GamessDFTRun('B3LYP','STO-3G',1,option,'water.xyz')
        monkeypatch.setattr(job,'make_input',stop)
        monkeypatch.setattr(GamessRunPack.gamess_run.Exe_Gamess,'exe_Gamess',lambda *args:'')
        monkeypatch.setattr(GamessRunPack.job_cleanup,'cleanup_gamess',lambda *args,**kwargs:None)
        with pytest.raises(RuntimeError,match='input inspected'):
            job.run_gamess()
        assert calls[-1]==('OPTIMIZE',[2,1])
