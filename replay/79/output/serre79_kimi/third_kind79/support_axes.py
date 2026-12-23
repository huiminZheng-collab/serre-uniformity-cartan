import sys
import core
from axis_driver79 import factor_for, ordinary_trace
from axis79 import setup


def run(D):
    cm = {-56: 0, -55: 1, -52: 2, -40: 4, -31: 5, -20: 6, -64: 0}[D]
    for index, (h, multiplicity) in enumerate(factor_for(D)):
        assert multiplicity == 1
        trace = 0 if pow(D % core.q, (core.q - 1) // 2, core.q) == core.q - 1 else ordinary_trace(D, h)
        core.note('axis start', D, index, 'factor', h, 'trace', trace)
        K, R, j, delta, U, V, ep, info, matrix = setup(D, h, trace, cm)
        assert info['D'] == D and info['n'] == (-D // 4 if D in (-56, -64) else 14)
        core.put(f'axis_{-D}_{index}.json', info)
        core.put(f'stage_axis_{-D}_{index}.json', {'stage': 'support_axis', 'D': D, 'factor_index': index, 'field_degree': K.degree(), 'marks': {k: len(v) for k, v in info['marks'].items()}, 'complete': True})
        core.note('axis complete', D, index, K.degree())


if __name__ == '__main__':
    for value in sys.argv[1:] or ['-64', '-55']:
        D = int(value)
        try:
            run(D)
        except Exception as exc:
            core.put(f'failure_axis_{-D}.json', {'stage': 'support_axis', 'D': D, 'complete': False, 'error_type': type(exc).__name__, 'error': str(exc)})
            raise
