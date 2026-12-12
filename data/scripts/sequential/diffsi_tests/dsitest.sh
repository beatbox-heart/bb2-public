#!/bin/bash
# Run one case of the diffsi device tests and print its row(s) of results;
# used by the Makefile in this directory (see there for the cases).
#
# Usage: dsitest.sh header mode|order|resid|mpi       print the table header
#        dsitest.sh mode  NAME dim n theta ht nsteps m ul isol
#        dsitest.sh order NAME dim n theta m ul          (rows for ht=0.4,0.2,0.1,0.05, T=2)
#        dsitest.sh resid NAME nx ny nz shape th0 th1 al theta ht ul isol
#        dsitest.sh mpi   NAME mode|resid ARGS...        (ARGS as above; one row per np in $NPS)
# Environment: BBXS, BBXP (sequential and MPI Beatbox), MPIRUN (e.g. "mpirun -np"),
#   NPS (numbers of processes), TLIM (time limit of a run, seconds), WORK (work directory).
#
# Columns:
#   hfe   ht divided by the forward Euler stability limit hx^2/(2*dim*D) (mode, order)
#   Ed    max|u - u_d|, u_d the exact solution of the theta-scheme; should be ~ tolerance
#   Es    max|u - u_s|, u_s the exact solution of the semi-discrete problem (time error)
#   rate  Es(2*ht)/Es(ht): 2 for theta=1, 4 for theta=0.5 (order)
#   Mc    |mean(u)-mean(u_0)|, mass conservation, meaningful for isol=1
#   Er    max|residual of the theta-scheme|, with L by the diff device (resid); <= tolerance
#   cps   V-cycles per step (- for plain GS)
set -u
set -f
here=$(cd "$(dirname "$0")" && pwd)
geomaker="$here/../elliptic_tests/mkgeom.pl"
BBXS=${BBXS:-bb2s}
BBXP=${BBXP:-bb2p}
MPIRUN=${MPIRUN:-mpirun -np}
NPS=${NPS:-1 2 4}
TLIM=${TLIM:-300}
WORK=${WORK:-work}
mkdir -p "$WORK"; cd "$WORK" || exit 1

# Run a command with a time limit of TLIM seconds (macOS has no timeout(1))
runlim() {
  "$@" & local pid=$!
  ( sleep $TLIM; kill -TERM $pid; sleep 5; kill -KILL $pid ) >/dev/null 2>&1 &
  local w=$!
  wait $pid; local rc=$?
  kill $w 2>/dev/null; wait $w 2>/dev/null
  return $rc
}
getval() { echo "$2" | sed -E "s/.*[ ]$1=([^ ]*).*/\1/"; }
# The last result line of a run (containing $1=), or FAILED with the reason
result() {
  local key="$1" out="$2" res
  res=$(echo "$out" | grep -E "$key=" | tail -1)
  if [ -z "$res" ]; then
    echo "FAILED: $(echo "$out" | grep -m1 -i -E 'error|abort|fault' || echo "timeout or crash (TLIM=$TLIM)")"
  else
    echo "$res"
  fi
}
# V-cycles per step from a debug file
cps() { local n; n=$(grep -c -E 'V-cycle [0-9]+ done' $1 2>/dev/null); [ "$n" = 0 ] && echo - || awk -v n=$n -v s=$2 'BEGIN{printf "%.1f", n/s}'; }
hfe() { awk -v d=$1 -v n=$2 -v h=$3 'BEGIN{hx=10.0/n; printf "%.0f", h/(hx*hx/(2*d*0.7))}'; }

# One run of dsi_mode.bbs: prints "Ed Es Mc cps"
mode_run() {	# bbx np name dim n theta ht nsteps m ul isol
  local bbx=$1 np=$2 name=$3; shift 3
  local nsteps=$5
  ln -sf "$here/dsi_mode.bbs" $name.bbs
  local out
  if [ $np = 0 ]; then out=$(runlim $bbx -nograph -- $name.bbs "$@" 50 2>&1)
  else out=$(runlim $MPIRUN $np $bbx -nograph -- $name.bbs "$@" 50 2>&1); fi
  local res; res=$(result Ed "$out")
  case $res in FAILED*) echo "$res"; return 1;; esac
  echo "$(getval Ed "$res") $(getval Es "$res") $(getval Mc "$res") $(cps $name.dbg $nsteps)"
}
# One run of dsi_resid.bbs: prints "Er cps"
resid_run() {	# bbx np name nx ny nz shape th0 th1 al theta ht ul isol
  local bbx=$1 np=$2 name=$3 nx=$4 ny=$5 nz=$6 shape=$7 th0=$8 th1=$9 al=${10}; shift 10
  "$geomaker" $nx $ny $nz $shape $th0 $th1 $al > $name.bbg
  ln -sf "$here/dsi_resid.bbs" $name.bbs
  local out
  if [ $np = 0 ]; then out=$(runlim $bbx -nograph -- $name.bbs $name.bbg $nx $ny $nz "$@" 50 2>&1)
  else out=$(runlim $MPIRUN $np $bbx -nograph -- $name.bbs $name.bbg $nx $ny $nz "$@" 50 2>&1); fi
  local res; res=$(result Er "$out")
  case $res in FAILED*) echo "$res"; return 1;; esac
  echo "$(getval Er "$res") $(cps $name.dbg 1)"
}

case $1 in
header)
  case $2 in
  mode)  printf "%-10s %3s %4s %5s %5s %4s %3s %3s %4s  %-11s %-11s %-11s %5s\n" \
	   case dim n theta ht hfe m ul isol Ed Es Mc cps ;;
  order) printf "%-10s %3s %4s %5s %5s %4s  %-11s %-11s %5s %5s\n" \
	   case dim n theta ht hfe Ed Es rate cps ;;
  resid) printf "%-10s %4s %4s %4s %-4s %5s %5s %3s %4s  %-11s %5s\n" \
	   case nx ny nz shp theta ht ul isol Er cps ;;
  mpi)   printf "%-10s %-5s %3s  %-11s %-11s %5s\n" case kind np Ed/Er Es cps ;;
  esac ;;

mode)
  name=$2 dim=$3 n=$4 theta=$5 ht=$6 nsteps=$7 m=$8 ul=$9 isol=${10}
  r=$(mode_run $BBXS 0 $name $dim $n $theta $ht $nsteps $m $ul $isol) || { printf "%-10s %s\n" $name "$r"; exit 1; }
  read Ed Es Mc c <<< "$r"
  [ $isol = 0 ] && Mc=-
  printf "%-10s %3s %4s %5s %5s %4s %3s %3s %4s  %-11s %-11s %-11s %5s\n" \
    $name $dim $n $theta $ht $(hfe $dim $n $ht) $m $ul $isol $Ed $Es $Mc $c ;;

order)
  name=$2 dim=$3 n=$4 theta=$5 m=$6 ul=$7
  prev=
  for k in "0.4 5" "0.2 10" "0.1 20" "0.05 40"; do
    set -- $k; ht=$1 nsteps=$2
    r=$(mode_run $BBXS 0 $name $dim $n $theta $ht $nsteps $m $ul 0) || { printf "%-10s %s\n" $name "$r"; exit 1; }
    read Ed Es Mc c <<< "$r"
    rate=-; [ -n "$prev" ] && rate=$(awk -v a=$prev -v b=$Es 'BEGIN{printf "%.2f", a/b}')
    prev=$Es
    printf "%-10s %3s %4s %5s %5s %4s  %-11s %-11s %5s %5s\n" \
      $name $dim $n $theta $ht $(hfe $dim $n $ht) $Ed $Es $rate $c
  done ;;

resid)
  name=$2 nx=$3 ny=$4 nz=$5 shape=$6 th0=$7 th1=$8 al=$9 theta=${10} ht=${11} ul=${12} isol=${13}
  r=$(resid_run $BBXS 0 $name $nx $ny $nz $shape $th0 $th1 $al $theta $ht $ul $isol) || { printf "%-10s %s\n" $name "$r"; exit 1; }
  read Er c <<< "$r"
  printf "%-10s %4s %4s %4s %-4s %5s %5s %3s %4s  %-11s %5s\n" \
    $name $nx $ny $nz $shape $theta $ht $ul $isol $Er $c ;;

mpi)
  name=$2 kind=$3; shift 3
  rc=0
  for np in $NPS; do
    if [ $kind = mode ]; then
      r=$(mode_run $BBXP $np $name "$@") || { printf "%-10s %-5s %3s  %s\n" $name $kind $np "$r"; rc=1; continue; }
      read E Es Mc c <<< "$r"
    else
      r=$(resid_run $BBXP $np $name "$@") || { printf "%-10s %-5s %3s  %s\n" $name $kind $np "$r"; rc=1; continue; }
      read E c <<< "$r"; Es=-
    fi
    printf "%-10s %-5s %3s  %-11s %-11s %5s\n" $name $kind $np $E $Es $c
  done
  exit $rc ;;

*) echo "unknown kind of test '$1'" >&2; exit 2 ;;
esac
