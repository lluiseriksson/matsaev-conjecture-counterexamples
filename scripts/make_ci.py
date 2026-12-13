#!/usr/bin/env python3
"""Generate .github/workflows/ci.yml; the Arb matrix has one job per (certificate, part)."""
import glob, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
stems = sorted(os.path.basename(f)[:-5] for f in glob.glob(os.path.join(ROOT, "certs", "interval_*.json")))
matrix = "\n".join('          - {cert: %s, part: %s}' % (s, p) for s in stems for p in ("tl", "l", "h"))
yml = r'''name: CI
on: [push, pull_request, workflow_dispatch]
defaults:
  run:
    shell: bash
jobs:
  python:
    runs-on: ubuntu-latest
    timeout-minutes: 120
    steps:
      - uses: actions/checkout@v4
      - uses: actions/setup-python@v5
        with: {python-version: "3.12"}
      - run: pip install numpy scipy mpmath python-flint pytest
      - name: AST audit (0,0,0)
        run: python verify/ast_audit.py verify/verify_zero_float.py
      - name: Layer (a) exact rational proof for p = 3
        run: python verify/verify_zero_float.py | tee vzf.txt && grep -q "^ALL_PASS$" vzf.txt
      - name: Layer (a) interval coverage and K <= B^p
        run: cd verify && python verify_intervals_arb.py --coverage-only
      - name: Layer (b) 50 digit audit
        run: python verify/hp_check.py | tee hp.txt && grep -q "^HP_ALL_PASS$" hp.txt
      - name: Layer (c) pytest -W error
        run: python -m pytest -W error -q tests
  arb:
    runs-on: ubuntu-latest
    timeout-minutes: 340
    strategy:
      fail-fast: false
      matrix:
        include:
MATRIX
    steps:
      - uses: actions/checkout@v4
      - uses: actions/setup-python@v5
        with: {python-version: "3.12"}
      - run: pip install python-flint
      - name: Layer (a) Arb replay ${{ matrix.cert }} part ${{ matrix.part }}
        run: cd verify && python verify_intervals_arb.py ${{ matrix.cert }} ${{ matrix.part }} | tee out.txt && grep -q "^ARB_ALL_PASS$" out.txt
  lean:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - name: Install Lean 4.36.0
        run: |
          curl -sSfL https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh | sh -s -- -y --default-toolchain leanprover/lean4:v4.36.0
          echo "$HOME/.elan/bin" >> $GITHUB_PATH
      - name: Layer (d) build with warnings as errors, axiom whitelist
        run: |
          cd lean
          lean --version | tee version.txt
          if ! grep -q "version 4.36.0" version.txt; then echo "wrong Lean version"; exit 1; fi
          lean -DwarningAsError=true Matsaev.lean | tee axioms.txt
          if grep -qE "sorryAx|Classical.choice" axioms.txt; then echo "forbidden axiom"; exit 1; fi
          bad="$(grep -oE "\[[^]]*\]" axioms.txt | tr -d '[] ' | tr ',' '\n' | grep -vE "^(propext|Quot.sound)?$" || true)"
          if [ -n "$bad" ]; then echo "axiom outside whitelist: $bad"; exit 1; fi
          if [ "$(grep -c "depends on axioms\|does not depend on any axioms" axioms.txt)" -lt 8 ]; then echo "missing axiom report"; exit 1; fi
          if grep -qE "\bsorry\b|\badmit\b|native_decide|^import" Matsaev.lean; then echo "forbidden token"; exit 1; fi
  paper:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - run: sudo apt-get update && sudo apt-get install -y texlive-latex-base texlive-latex-recommended texlive-latex-extra texlive-fonts-recommended
      - name: Layer (e) build paper, zero warnings and zero bad boxes
        run: |
          cd paper
          pdflatex -interaction=nonstopmode -halt-on-error main.tex > /dev/null
          pdflatex -interaction=nonstopmode -halt-on-error main.tex > /dev/null
          if grep -qE "Warning|Overfull|Underfull" main.log; then grep -E "Warning|Overfull|Underfull" main.log; exit 1; fi
      - name: No dashes in the paper source
        run: |
          if grep -nP -- "--|\x{2014}|\x{2013}" paper/main.tex paper/intervals_table.tex; then exit 1; fi
'''
with open(os.path.join(ROOT, ".github", "workflows", "ci.yml"), "w") as fh:
    fh.write(yml.replace("MATRIX", matrix))
print(len(stems), "certificates")
