"""Each failure must come from the integer checker, not an external process."""
from copy import deepcopy
from check import CASES, target, load, verify, need


def rejects(a, base, modify, reason):
    trial = deepcopy(base)
    modify(trial)
    try:
        verify(a, trial)
    except ValueError as exc:
        need(str(exc).startswith(reason), f'unexpected failure for {a}: {exc}')
        return
    raise RuntimeError(f'corrupt certificate accepted for {a}')


def check(a):
    base = load(a)
    need(verify(a, base) > target(a), 'positive control')
    rejects(a, base, lambda t: t.update(active=0), 'active parameter mismatch')
    rejects(a, base, lambda t: t.update(lower=t['lower']+1), 'incorrect reported data')
    rejects(a, base, lambda t: t['minima'].update(T=t['minima']['T']+1), 'incorrect reported data')
    rejects(a, base, lambda t: t['weights'].update({'spread:2:0': -1}), 'negative spread')
    rejects(a, base, lambda t: t['weights'].update({'cap:3': -1}), 'negative cap')
    rejects(a, base, lambda t: t['weights'].clear(), 'insufficient bound')
    rejects(a, base, lambda t: t['weights'].update({'C:2': 10**14}), 'insufficient bound')
    rejects(a, base, lambda t: t['weights'].update({'spread:2:13': 1}), 'unexpected keys')
    if a >= 16:
        for name in ('mint', 'maxt'):
            key = f'{name}:4:1'
            rejects(a, base, lambda t: t['weights'].update({key: -1}), 'negative outside')
        rejects(a, base, lambda t: t['weights'].update({'sig:0:1': 10**14}), 'insufficient bound')
        rejects(a, base, lambda t: t['weights'].update({'rank:4': 10**14}), 'insufficient bound')
        rejects(a, base, lambda t: t['weights'].update({'n3:1:0:0:0': 10**14}), 'insufficient bound')


if __name__ == '__main__':
    for a in CASES:
        check(a)
    print('Seven positive checks passed. All 71 corrupt certificates rejected.')
