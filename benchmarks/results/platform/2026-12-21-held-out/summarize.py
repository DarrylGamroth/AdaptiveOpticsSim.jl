"""Pair signs within each sky, then give each independent sky equal weight."""
import csv
import math
import statistics as stats
import sys
from itertools import product
from pathlib import Path


def summarize(folder):
    data = {}
    with (folder / 'science.csv').open() as source:
        for row in csv.DictReader(source):
            key = tuple(row[k] for k in ('seed', 'signal', 'mode', 'method', 'inner', 'outer', 'nm'))
            assert key not in data
            values = {k: float(v) for k, v in row.items() if k not in ('signal', 'method')}
            assert all(map(math.isfinite, values.values()))
            assert values['flux'] > 0 and values['contrast'] > 0
            assert values['error_nm'] == values['estimate_nm'] - values['nm']
            data[key] = values
    methods = ('uncorrected', 'flat', 'paired', 'perfect', 'centered', 'gain', 'full')
    bands = (('2', '4'), ('4', '6'), ('6', '10'), ('2', '10'))
    assert len(data) == 4 * 3 * 2 * 7 * 4 * 3
    with (folder / 'summary.csv').open('w') as output, (folder / 'by_sky.csv').open('w') as individual:
        sky = csv.writer(individual, lineterminator='\n')
        sky.writerow(('seed', 'signal', 'mode', 'method', 'inner', 'outer', 'null_rms_nm',
                      'odd_gain', 'negative_error_nm', 'positive_error_nm', 'cross_rms_nm',
                      'flux_ratio', 'null_delta_pct', 'delta_pct', 'excess_pp'))
        w = csv.writer(output, lineterminator='\n')
        w.writerow(('signal', 'mode', 'method', 'inner', 'outer', 'null_rms_nm',
                    'odd_gain', 'negative_error_nm', 'positive_error_nm', 'cross_rms_nm',
                    'flux_ratio', 'null_delta_pct', 'delta_pct', 'excess_pp',
                    'null_se_pct', 'delta_se_pct', 'excess_se_pp'))
        for signal, mode, method, band in product(('static', 'reversal', 'drift'), ('29', '30'), methods, bands):
            samples = []
            for seed in range(113, 117):
                def triple(name):
                    return [data[str(seed), signal, mode, name, *band, h] for h in ('-10', '0', '10')]
                neg, zero, pos = triple(method)
                a, b, c = triple('uncorrected')
                assert b['rms_nm'] == 0
                if method in ('perfect', 'paired'):
                    assert zero['rms_nm'] == 0
                if method == 'perfect':
                    for r in (neg, zero, pos):
                        assert math.isclose(r['contrast'], b['contrast'], rel_tol=1e-10)
                null = 100 * (zero['contrast'] / b['contrast'] - 1)
                delta = 100 * ((neg['contrast'] + pos['contrast']) /
                               (a['contrast'] + c['contrast']) - 1)
                samples.append((zero['rms_nm'], (pos['estimate_nm'] - neg['estimate_nm']) / 20,
                                neg['error_nm'], pos['error_nm'],
                                math.hypot(neg['cross_nm'], pos['cross_nm']) / math.sqrt(2),
                                (neg['flux'] + pos['flux']) / (a['flux'] + c['flux']),
                                null, delta, delta - null))
                sky.writerow((seed, signal, mode, method, *band, *samples[-1]))
            columns = list(zip(*samples))
            w.writerow((signal, mode, method, *band, *map(stats.mean, columns),
                        *(stats.stdev(col) / math.sqrt(len(col)) for col in columns[-3:])))


if __name__ == '__main__':
    summarize(Path(sys.argv[1]))
