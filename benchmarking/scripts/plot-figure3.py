#!/usr/bin/env python3
"""Figure 3: recall and search time of PEPMatch 2.0 and general-purpose aligners.

Rebuilds the paper's existing Figure 3 layout (COSMIC and CEDAR on top, the 5,000-query
2-indel synthetic set centred below; bars = search time, line = recall) from the
benchmarking.py tables of one run, so every value traces to a result file.

  plot-figure3.py --results results/figure3-23138510 --outdir results/figures-annotation
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

BAR, LINE = '#6c63d6', '#e23c33'          # the paper's Figure 3 colours
ORDER = [('PEPMatch', 'PEPMatch 2.0'), ('BLAST (short)', 'BLAST\n(short)'),
         ('BLAST (default)', 'BLAST\n(default)'), ('DIAMOND', 'DIAMOND'),
         ('MMseqs2', 'MMseqs2')]
PANELS = [
  ('cosmic_indel', 'COSMIC (3,510 queries, 9-mers, 1-indel)'),
  ('cedar_indel', 'CEDAR (56 peptides, 8–26 aa, 1-indel)'),
  ('synth_2indel_5k', 'Synthetic (5,000 queries, 8–25 aa, 2-indel)'),
]


def panel(ax, rows, title):
  by = {r['Method']: r for r in rows}
  missing = [m for m, _ in ORDER if m not in by or by[m]['Status'] != 'OK']
  if missing:
    raise SystemExit(f'Refusing to plot {title}: missing or failed {missing}')
  times = [float(by[m]['Searching (s)']) for m, _ in ORDER]
  recall = [float(by[m]['Recall (%)']) for m, _ in ORDER]
  x = range(len(ORDER))

  ax.bar(x, times, width=0.62, color=BAR, zorder=2)
  ax.set_ylim(0, max(times) * 1.18)
  ax.set_ylabel('Search time (s)', fontsize=12, fontweight='bold')
  ax.set_xticks(list(x))
  ax.set_xticklabels([lab for _, lab in ORDER], fontsize=10.5)
  ax.grid(True, axis='y', color='#d9d9d9', linewidth=0.8, zorder=0)
  ax.set_title(title, fontsize=13, fontweight='bold', pad=10)

  ax2 = ax.twinx()
  ax2.plot(list(x), recall, color=LINE, marker='o', markersize=10, linewidth=3, zorder=3)
  ax2.set_ylim(-5, 115)
  ax2.set_yticks([0, 20, 40, 60, 80, 100])
  ax2.set_ylabel('Recall (%)', fontsize=12, fontweight='bold', color=LINE)
  ax2.tick_params(axis='y', colors=LINE)
  for xi, r in zip(x, recall):
    ax2.text(xi, r + 4, f'{r:g}', ha='center', va='bottom', fontsize=11, fontweight='bold',
             color=LINE, path_effects=[pe.withStroke(linewidth=3, foreground='white')])
  return times, recall


def main():
  p = argparse.ArgumentParser(description=__doc__,
                              formatter_class=argparse.RawDescriptionHelpFormatter)
  p.add_argument('--results', required=True)
  p.add_argument('--outdir', required=True)
  args = p.parse_args()
  res, outdir = Path(args.results), Path(args.outdir)
  outdir.mkdir(parents=True, exist_ok=True)

  plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'],
                       'pdf.fonttype': 42, 'ps.fonttype': 42})
  fig = plt.figure(figsize=(11.8, 8.9))
  gs = fig.add_gridspec(2, 4, hspace=0.45, wspace=0.9)
  axes = [fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]), fig.add_subplot(gs[1, 1:3])]
  for ax, (ds, title) in zip(axes, PANELS):
    with open(res / f'{ds}_benchmarking.tsv') as f:
      times, recall = panel(ax, list(csv.DictReader(f, delimiter='\t')), title)
    print(f'{ds:16s} time {times}  recall {recall}')

  handles = [plt.Rectangle((0, 0), 1, 1, color=BAR),
             plt.Line2D([], [], color=LINE, marker='o', markersize=10, linewidth=3)]
  fig.legend(handles, ['Search time (s)', 'Recall (%)'], loc='upper center', ncol=2,
             frameon=False, fontsize=13, bbox_to_anchor=(0.5, 0.995))
  stem = outdir / 'aligner-recall-time'
  for ext in ('png', 'pdf'):
    fig.savefig(f'{stem}.{ext}', dpi=200, bbox_inches='tight', facecolor='white')
  print(f'wrote {stem}.png/.pdf')


if __name__ == '__main__':
  main()
