import core

if __name__ == '__main__':
    for b in range(1, core.c + 1):
        F = core.cusp(b, 6 * core.q + 1)
        assert len(F) == core.h
        core.note('cached', b, 6 * core.q + 1)
    core.put('stage_precache.json', {'stage': 'cusp_cache', 'cusps': core.c, 'terms': 6 * core.q + 1, 'complete': True})
    core.note('PASS cusp cache')
