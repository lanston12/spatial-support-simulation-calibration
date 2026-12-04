"""Check the exact Python interpreter used by MATLAB; never install packages."""
import sys
import traceback


def main():
    print('Executable:', sys.executable)
    print('Python:', sys.version.replace('\n', ' '))
    if sys.version_info < (3, 9):
        raise RuntimeError('Python 3.9 or newer is required for this package.')
    import numpy as np
    import scipy
    from scipy.optimize import linprog, minimize, minimize_scalar, brentq
    print('NumPy:', np.__version__)
    print('SciPy:', scipy.__version__)
    # Test the actual optimization backends, not just importability.
    lp = linprog([-1.0], bounds=[(0.0, 1.0)], method='highs')
    sl = minimize(lambda x: float((x[0] - 0.5)**2), [0.0],
                  method='SLSQP', bounds=[(0.0, 1.0)])
    if not lp.success or abs(lp.x[0] - 1.0) > 1e-7:
        raise RuntimeError('SciPy HiGHS self-test failed: ' + str(lp.message))
    if not sl.success or abs(sl.x[0] - 0.5) > 1e-5:
        raise RuntimeError('SciPy SLSQP self-test failed: ' + str(sl.message))
    print('R4_PREFLIGHT_OK')


if __name__ == '__main__':
    try:
        main()
    except Exception:
        traceback.print_exc()
        print('R4_PREFLIGHT_FAILED', file=sys.stderr)
        sys.exit(1)
