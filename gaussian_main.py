"""Example: python gaussian_main.py molecule.sdf ["opt energy homolumo dipole"]."""

import argparse

from qcforever.gaussian_run import GaussianRunPack


def main():
    parser = argparse.ArgumentParser(description='Run QCforever using Gaussian')
    parser.add_argument('input_file')
    parser.add_argument('options', nargs='?', default='opt energy homolumo dipole')
    parser.add_argument('--functional', default='B3LYP')
    parser.add_argument('--basis', default='STO-3G')
    parser.add_argument('--nproc', type=int, default=1)
    parser.add_argument('--memory', default='')
    parser.add_argument('--solvent', default='0')
    parser.add_argument('--restart', action='store_true',
                        help='Keep checkpoint files for subsequent calculations')
    args = parser.parse_args()
    job = GaussianRunPack.GaussianDFTRun(args.functional, args.basis, args.nproc,
                                        args.options, args.input_file, solvent=args.solvent,
                                        restart=args.restart, pklsave=True)
    job.mem = args.memory
    result = job.run_gaussian()
    print(result)
    return 0 if result['log'] == 'normal' else 1


if __name__ == '__main__':
    raise SystemExit(main())
