#!/bin/zsh
# waits for the D run, then locates the Hopf point at D = 4, 5, 6 (one process at a time)
while pgrep -f hopf_D.py > /dev/null; do sleep 5; done
C=$(cd "$(dirname "$0")" && pwd)
nice -n 10 "${PY:-python3}" "$C/hopf_kappa.py" 4 1.9154446898931115 1.2439879248968544 0.2586698339 3.502248797 0.005 0.3 > "${OUT:-.}/hopf_k_D4.jsonl" 2>&1
nice -n 10 "${PY:-python3}" "$C/hopf_kappa.py" 5 2.036666357811153 1.084647758568574 0.31456395175996643 3.7901171784109224 0.005 0.4 > "${OUT:-.}/hopf_k_D5.jsonl" 2>&1
nice -n 10 "${PY:-python3}" "$C/hopf_kappa.py" 6 2.176286413045793 0.9876527546543659 0.3516833317400159 4.097897151828809 0.005 0.5 > "${OUT:-.}/hopf_k_D6.jsonl" 2>&1
