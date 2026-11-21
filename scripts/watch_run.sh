#!/bin/bash
# RareFold run kuzatuvchisi: box tugashi, HAQIQATAN yangi xato, o'lik worker.
# Har hodisa bitta stdout qatori. Hech narsa o'chirmaydi.
cd /home/md/Desktop/Shavkat_PhD/RareFold_PTM
KEY=$HOME/.ssh/farmi_fleet
KH="$HOME/.ssh/known_hosts /home/md/Desktop/Shavkat_PhD/Fleet/tools/known_hosts"
KNOWN=" $(awk -F'\t' 'NR>1 && $2==0 {printf "%s ", $1}' benchmark/target_verify.tsv) "
SEEN=""; DONE=""
target_of() {
  if [ "$1" = "3090" ]; then bash /home/md/Desktop/Shavkat_PhD/Fleet/tools/dom_connect.sh 2>/dev/null
  else awk -F'\t' -v n="$1" '$1==n {print $2}' /home/md/Desktop/Shavkat_PhD/Fleet/tools/boxes.tsv; fi
}
while true; do
  alldone=1
  for b in 3090 4070Ti_1 4080super 4070Ti_2; do
    t=$(target_of "$b")
    if [ -z "$t" ]; then echo "OGOH $b: marshrut topilmadi"; alldone=0; continue; fi
    # ⚠ worker sonini ps bilan, BUYRUQQA ANIQ bog'langan namuna orqali sanaymiz.
    # pgrep/grep namunasi buyruq satrining o'zida uchrab, bu loyihada TO'RT marta yolg'on
    # natija berdi (o'z shelini o'ldirish, guard'ning noto'g'ri ishlashi, soxta hisob).
    stat=$(timeout 40 ssh -i "$KEY" -o BatchMode=yes -o ConnectTimeout=10 -o "UserKnownHostsFile=$KH" -n "$t" 'echo "$(grep -c "  OK " ~/rf_run.log) $(ps -eo args= | grep -c "^bash \./worker\.sh$") $(grep -c RUN_DONE ~/rf_run.log)"' 2>/dev/null)
    if [ -z "$stat" ]; then echo "OGOH $b: ssh javob bermadi"; alldone=0; continue; fi
    read -r ok w d <<< "$stat"
    errs=$(timeout 40 ssh -i "$KEY" -o BatchMode=yes -o ConnectTimeout=10 -o "UserKnownHostsFile=$KH" -n "$t" 'grep XATO ~/rf_run.log | tr -s " " | cut -d" " -f3 | sort -u' 2>/dev/null)
    for s in $errs; do
      case "$KNOWN" in *" $s "*) continue ;; esac
      case "$SEEN" in *" $b:$s "*) continue ;; esac
      SEEN="$SEEN $b:$s "
      echo "YANGI XATO $b: $s — ma'lum 26 saytdan EMAS"
    done
    if [ "${d:-0}" -ge 1 ] && [ "${w:-0}" -eq 0 ]; then
      case "$DONE" in *" $b "*) ;; *) DONE="$DONE $b "; echo "TUGADI $b: $ok bashorat" ;; esac
    elif [ "${w:-0}" -eq 0 ]; then
      echo "OGOH $b: worker O'LIK, RUN_DONE yo'q ($ok bashorat)"; alldone=0
    else
      alldone=0
    fi
  done
  if grep -q BOLTZ_PILOT_DONE benchmark/p4_boltz_pilot.log 2>/dev/null; then
    case "$DONE" in *" boltz "*) ;; *) DONE="$DONE boltz "; echo "BOLTZ PILOT: $(grep TUGADI benchmark/p4_boltz_pilot.log)" ;; esac
  fi
  if [ "$alldone" -eq 1 ]; then echo "HAMMA RAREFOLD BOXLAR TUGADI"; exit 0; fi
  sleep 90
done
