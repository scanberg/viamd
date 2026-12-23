#!/bin/zsh
# shots.sh a,b,c  -> out/<name>.png
S=${RT_OUT:?where the runs and pictures go}
mkdir -p $S/${R:=run}; cp -n $S/run/imgui.ini $S/$R/; [[ -n $INI ]] && sed -i "" "$INI" $S/$R/imgui.ini; cd $S/$R
VIAMD_BACKGROUND=1 VIAMD_SHOTS=$1 AO_SHADER_ROOT=${SH:-$S/sh} AO_SHOT_OUT=${O:=$S/out} $S/v/build/bin/viamd ${2:-$WORKSPACE} > log.txt 2>&1 &
P=$!
for i in {1..${T:-90}}; do sleep 1; kill -0 $P 2>/dev/null || break; grep -aq "GPU Hang" log.txt && { kill $P; echo HANG; break; }; done
kill $P 2>/dev/null && echo "killed after timeout"
pgrep -fl bin/viamd; ls -la $S/out
