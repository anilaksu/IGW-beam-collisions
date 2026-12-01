#!/bin/bash
# steady control-volume energy balance of the whole field (mother waves and secondary waves) of
# the Gaussian collisions of Table CVBudget: for each run, the control volume is the box of
# post/cvBox.m that keeps the effective forcing regions of the wave makers (|G| >= e^-2)
# outside; the wave-maker forcing is written by igwdns (dump_forcing = 1, no time steps) into a
# scratch folder, post/controlVolumeTotal.m evaluates the balance of every stored harmonic in
# the box and post/cvTheory.m the theoretical dissipation, and the forcing files are deleted;
# results in post/wide/<run>_cvtotal.mat (summary: cvTotalTable.m)
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
runs="wideA_phi30 wideA_phi60 wideA_phi90 wideA_phi120 wideB_phi30 wideB_phi60 wideU_phi120 wideU_phi150 wideD_phi60 wideD_phi90 wideD_phi120"
for c in ${1:-$runs}; do
  d=${TMPDIR:-/tmp}/forcing_$c; mkdir -p $d
  (cat cases/$c.txt; echo "dump_forcing = 1") | sed "s#^output_dir.*#output_dir = $d#" > $d/in.txt
  mpirun --allow-run-as-root -np 2 ./igwdns $d/in.txt < /dev/null > $d/log.txt 2>&1
  case $c in wideU*) pm=-1; sd=up ;; wideD*) pm=-1; sd=dn ;; *) pm=1; sd=dn ;; esac
  (cd post && octave -q --eval "rd = fullfile('..','runs','$c'); M = readRunMeta(rd); [box, fV] = cvBox(M, 2); B = controlVolumeTotal(rd, box, [], '$d'); B.box = box; B.fV = fV; B.theory = cvTheory(M, box, [], $pm, '$sd', []); save(fullfile('wide','${c}_cvtotal.mat'), 'B');")
  rm -rf $d
  echo "$(date +%T) $c done"
done
