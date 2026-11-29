"""Example: python gamess_main.py molecule.sdf ["opt energy homolumo dipole"]."""

import argparse

from qcforever.gamess_run import GamessRunPack


def main():
    parser = argparse.ArgumentParser(description='Run QCforever using GAMESS')
    parser.add_argument('input_file')
    parser.add_argument('options', nargs='?', default='opt energy homolumo dipole')
    parser.add_argument('--functional', default='B3LYP')
    parser.add_argument('--basis', default='3-21G')
    parser.add_argument('--nproc', type=int, default=1)
    parser.add_argument('--memory', default='')
    parser.add_argument('--solvent', default='0')
    parser.add_argument('--gamess-version', default='00',
                        help='Version suffix passed to rungms (default: 00)')
    args = parser.parse_args()
    job = GamessRunPack.GamessDFTRun(args.functional, args.basis, args.nproc,
                                        args.options, args.input_file, solvent=args.solvent,
                                        pklsave=True)
    job.mem = args.memory
    job.gamessversion = args.gamess_version
    result = job.run_gamess()
    print(result)
    return 0 if result['log'] == 'normal' else 1


if __name__ == '__main__':
    raise SystemExit(main())
