#!/usr/bin/env python3
"""Figure 4: PEPMatch 2.0 vs naive brute force, search time over 100 -> 100,000 queries.

One panel per indel count, in the paper's existing Figure 4 style (red dashed brute
force, blue solid PEPMatch, log-log, speedup arrow at the largest N).

Sources, both read from files -- no number is typed into this script:
  * PEPMatch: the annotation-speedup validation run (validate-annotation-speedup.py,
    `new` code), FIRST repeat -- the single-run protocol every published number used,
    brute force included.
  * Brute force: results/synth-scaling-naive/, unchanged by the speedup (it never runs
    PEPMatch code). Also the source of PEPMatch's one-time index build time, which the
    speedup does not touch either (same engine).

  plot-figure4.py --validation results/annotation-validation-23130188 \
                  --bf results/synth-scaling-naive --outdir results/figures-annotation
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

BENCH = Path(__file__).resolve().parents[1]
BLUE, RED = '#3b5bdb', '#e23b3b'          # the paper's Figure 4 colours
INK, MUTED, GRID = '#000000', '#888888', '#e0e0e0'
SIZES = [('100', 100), ('1k', 1_000), ('10k', 10_000), ('100k', 100_000)]


def read_tsv(path):
  with open(path) as f:
    return list(csv.DictReader(f, delimiter='\t'))


def main():
  p = argparse.ArgumentParser(description=__doc__,
                              formatter_class=argparse.RawDescriptionHelpFormatter)
  p.add_argument('--validation', required=True)
  p.add_argument('--bf', default=str(BENCH / 'results' / 'synth-scaling-naive'))
  p.add_argument('--outdir', default=str(BENCH / 'results' / 'figures-annotation'))
  args = p.parse_args()
  outdir = Path(args.outdir)
  outdir.mkdir(parents=True, exist_ok=True)

  pep = {r['dataset']: r for r in read_tsv(Path(args.validation) / 'validation-summary.tsv')}
  plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'],
                       'pdf.fonttype': 42, 'ps.fonttype': 42})

  for d in (1, 2):
    xs, pm, bf, build = [], [], [], None
    for label, n in SIZES:
      ds = f'synth_{d}indel_{label}'
      row = pep[ds]
      if row['identical'] != 'yes' or row['recall'] != '100.0':
        raise SystemExit(f'Refusing to plot {ds}: identical={row["identical"]} '
                         f'recall={row["recall"]}')
      table = {r['Method']: r for r in read_tsv(Path(args.bf) / f'{ds}_benchmarking.tsv')}
      b = table['Brute Force (naive)']
      if b['Recall (%)'] != '100.0':
        raise SystemExit(f'Refusing to plot {ds}: brute force recall {b["Recall (%)"]}')
      xs.append(n)
      pm.append(float(row['new_first_s']))
      bf.append(float(b['Searching (s)']))
      if n == 100_000:
        build = float(table['PEPMatch']['Proteome Preprocessing (s)'])

    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    ax.plot(xs, bf, color=RED, linestyle='--', marker='s', markersize=9, linewidth=3,
            label='Brute Force (naive)', zorder=3)
    ax.plot(xs, pm, color=BLUE, linestyle='-', marker='o', markersize=9, linewidth=3,
            label='PEPMatch 2.0', zorder=3)
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xticks(xs)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{int(v):,}'))
    ax.set_xlim(70, 145_000)
    ax.grid(True, which='major', color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ('top', 'right'):
      ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
      ax.spines[side].set_color('#aaaaaa')
    ax.tick_params(labelsize=11)
    ax.set_xlabel('Query count', fontsize=13, color=INK)
    ax.set_ylabel('Search time (s)', fontsize=13, color=INK)
    ax.set_title(f'Synthetic {d}-indel: PEPMatch 2.0 vs Brute Force', fontsize=14,
                 fontweight='bold', color=INK, pad=10)
    ax.legend(fontsize=12, frameon=False, loc='upper left')

    # Speedup arrow at the largest N, as in the original panels.
    speed = bf[-1] / pm[-1]
    ax.annotate('', xy=(xs[-1], pm[-1] * 1.25), xytext=(xs[-1], bf[-1] / 1.25),
                arrowprops=dict(arrowstyle='<->', color='#444444', lw=1.8))
    mid = (pm[-1] * bf[-1]) ** 0.5
    ax.text(xs[-1] / 1.35, mid, f'~{speed:,.0f}x\nfaster', ha='right', va='center',
            fontsize=13, fontweight='bold', color='#333333')

    fig.text(0.5, 0.01, 'Both methods return 100% recall at every query count. PEPMatch '
             f'also pays a one-time {build:.1f} s index build (not shown).',
             ha='center', va='bottom', fontsize=9.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    stem = outdir / f'scaling-time-{d}indel'
    for ext in ('png', 'pdf'):
      fig.savefig(f'{stem}.{ext}', dpi=200, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print(f'{d} indel: PEPMatch {pm} s | brute force {bf} s | ~{speed:,.0f}x at 100k | '
          f'index build {build:.3f} s -> {stem}.png')


if __name__ == '__main__':
  main()
