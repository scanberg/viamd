#!/bin/zsh
# pv.sh workspace outdir "name:key=val,key=val" ...
S=${RT_OUT:?where the runs and pictures go}; w=$1; o=$2; shift 2; mkdir -p $o; L=(); SH=$S/shr/${R:-runV}; export SH
for a in "$@"; do n=${a%%:*}; c=${a#*:}; mkdir -p $SH/$n; [[ $a == *:* ]] && print -l ${(s:,:)c} > $SH/$n/proto.cfg || : > $SH/$n/proto.cfg; L+=$n; done
AO_PROTO=$S/proto AO_WAIT=2 T=${T:-45} O=$o R=${R:-runV} $S/shots.sh ${(j:,:)L} $w >/dev/null
grep -aE "PROTO|rror" $S/${R:-runV}/log.txt | grep -v "had 6942" | cut -c1-260 | sort -u | head -${LINES_MAX:-25}
