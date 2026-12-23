#!/bin/zsh
# Makes images of a workspace, ray traced or not, with what the light was at their pixels (src/raytrace_measure.inl):
#
#   tools/raytrace/measure.sh <viamd> <workspace> <outdir> "name:key=value,key=value" ...
#
# The application runs behind the other windows, in a directory of its own, with the settings it comes with, and quits when
# done. T: the seconds it may take (60).
app=${1:A}; workspace=${2:A}; out=$3; shift 3
mkdir -p $out/run; out=${out:A}; cd $out/run
rm -f imgui.ini
VIAMD_BACKGROUND=1 VIAMD_RT_MEASURE="$out;${(j:;:)@}" $app $workspace > log.txt 2>&1 &
pid=$!
for i in {1..$((${T:-60} * 5))}; do
    sleep 0.2
    kill -0 $pid 2>/dev/null || break
    grep -aq "GPU Hang" log.txt && { echo "the GPU hung"; break; }
done
kill $pid 2>/dev/null && echo "stopped after ${T:-60} s"
grep -aE "^MEASURE|Ray tracing|[Ee]rror" log.txt | sort -u | head -${LINES_MAX:-30}
