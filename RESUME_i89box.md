# RESUME: #89 far box, state at 16:55 UTC 28 Dec 2026 (agent on dh610-fedora)

Worktree `/home/nathan/Worktrees/choptuik-large-d/wip-i89-far-box`, branch `wip/i89-far-box`, code frozen at 1510c3c2f
(solver/inner_conv/far_box_*.py: change nothing until t5's review result). Python
`/home/nathan/Source/venv-1326n/bin/python`. Outputs `/home/nathan/Source/out-i89box` (= OUT). Raw folder
`I89-farbox-dh610` (recipe in the task's raw-push notes; not pushed since the morning; push with the exclusions:
nodes_*, enc14, enc20, X*.npz, X98.npz, tmp dirs, files over 90 MB). No claim about D 100-175 is certified. No node job
runs before t5 says so.

## Done
- Test C (nodes n0, n40 on the new r40): OUT/partF/C/node_n0.json, node_n40.json, margins_C.txt (3.596 at dH x1, 1.885
  at x1.05), refusal_control.txt.
- Own-e refine of nodes 1, 2, 20, 40 (refine2/r1, r2, r20, r40 .npz); node 0 needs none (refine/r0.npz); 39 by dh370
  (refine2/r39.npz).
- Defect bounds: r0 (old code; dh370 reruns), new r40 (dh610 and dh370 agree), r20; node1 running.
- Cost: partF/fullrun_estimate.txt (nodes: 45 h two at a time at 8 threads, 63 h one at a time at 16; proof/A_far_box.md
  5.11).

## Running (all `systemctl --user`, units named i89*)
| unit | what |
|---|---|
| i89w0c | refine worker, 4 threads: 1 5 9 13 17 (stopped by i89ho0 after node 17) |
| i89w1b | refine worker: 2 6 10 14 18 (stopped by i89ho1 after node 18) |
| i89w2b | refine worker: 37 33 29 25 21 |
| i89w3b | refine worker: 38 34 30 26 22 |
| i89ho0, i89ho1 | handover.sh: after 17 / 18 stop w0c / w1b, start units i89w0ch / i89w1bh = worker2.sh (skips a node whose refine2/rK.npz exists) on 3 7 11 15 19 / 4 8 12 16 |
| i89dw | defect runner, dworker.sh 8: one bound at a time, 8 threads, each node of my 29 as soon as its refine log says "saved ... |X'PF| <= 4e-16"; order 1 2 5 6 9 10 ... 38 3 4 7 8 11 12 15 16 19; end it with `touch partF/defect/dworker.stop` once all 29 have defect.json (it never exits by itself) |
Stopped on purpose: i89pub (to-dh370 publisher; dh370 now takes only 0 and 40 and its own nine). dh370 (t5 runs it):
refine and bound of 39 36 35 32 31 28 27 24 23, bounds of 0 and 40. Its r files arrive in partF/refine2/ with their
sha256 in partF/from-dh370/list.txt, its defect.json in partF/defect/nodeN/ (host record partF/from-dh370/h370.json).
Rule kept: workers 4 threads each; if load >20 stop w2b and w3b first, then w0c, w1b (test C is over, so this is only
for the bounds). Logs: partF/own_all/logs/{enc,refine}K.log, rc lines in partF/own_all/rc.txt ("k N enc|refine rc=0
HH:MM"). Per node about 40 min (enclosure 15-20, refine 22-30). Forecast: all 29 refined by about 22:30 UTC; bounds
about 42-70 min each, so the runner ends about 12:00 UTC 29 Dec.

## Left (in order)
1. Every node k in 0..40 has a refined r file with |X'PF| <= 4e-16 and a defect.json in partF/defect/nodeK/ (node 20:
   node20; node 0 and 40: from dh370 or dh610's node40; all with code hashes of commit 0ec70eefc: check with the join).
2. One folder of refined files, r0 from partF/refine/, the rest from partF/refine2/, named r<k>.npz:
   `mkdir partF/refine_all; cp` (the closing reads DIR/r<k>.npz; far_box_centre.py's numbering, k = 0 at the top).
3. Plan:
   `cd solver/inner_conv; python far_box_centre.py plan OUT/partF/refine_all --prefix=r --out=OUT/partF/plan_all.json
--J=90 --M=37 --M2=158 --Lm=216 --N1=140 --J0=90`
   (the fixed numbers are spec_n0.json's; plan_C_new.json shows the layout). It must list 41 nodes.
4. Hosts and join: `python far_box_defect_join.py host --out=HOST.json` on each host (h610.json is in
   partF/defect/join_test/ from this machine, h370.json from dh370); a HOSTS.json is the list of both records
   (partF/defect/join_test/hosts.json is the layout). Then
   `python far_box_defect_join.py merge --plan=plan_all.json --dir=OUT/partF/defect_all --out=OUT/partF/DEFECTS.json
--commit=0ec70eefc --hosts=HOSTS.json`
   with DIR/d<k>.json flat: first `mkdir partF/defect_all` and copy each node<k>/defect.json to defect_all/d<k>.json
   (d0.json of r0 is the OLD-code file: use dh370's rerun; join_test/ has the layout). It refuses a file made by other
   code, a missing node, a host not listed, or differing versions.
5. Closing:
   `python far_box_close_files.py box --dir=OUT/partF/refine_all --prefix=r --defects=DEFECTS.json --ea=1/173
--eb=1/98 --N=41 --Bg=1e4 --rhog=3 ...`
   (options of far_box_close.py box; closeC2.py shows the constants stand-ins for the part that needs the nodes'
   certified values). The margin must be >1 at dH x1 and the aim is >= 1.5 at x1.05.
6. Node jobs (after t5's word, two at a time at 8 threads each, 21 GiB each): `far_box_job.py run --spec --out --tmp`
   per node (partF/C/run_node2.sh, spec_n0b.json, spec_n40c.json are the examples; spec needs each node's e and centre
   file); then
   `far_box_job.py merge --plan=plan_all.json --nodes=... --out=MERGED.json --record=REC.json --close=CLOSE.json
--poly=POLY.json`:
   refuses a node whose centre sha is not the plan's.
7. Ends and cone (far_box_cone.py, far_box_ends.py; proof/A_far_box_ends.md): need the box polynomial from all 41
   refined centres (`far_box_ends.py mkcheb`, `far_box_cone.py topoly`), the record, J0 90, r_unique 4.1431e-12 and
   7.6074e-14 of the two old proofs.
8. End lints from the worktree root: `python3 wrap_prose.py --since origin/main` (never `--write` without a file),
   `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`, `check_csv_makers.py`,
   `solver/proof/check_la_sites.py`.
9. REPORT.md in OUT, copied as REPORT_i89box.md in a last commit; raw push; hc message with verdict and branch tip.

## Pitfalls
- Never edit a running bash script (worker.sh, dworker.sh, handover.sh are running): new file instead.
- A background `wait-arriba log` ends at its timeout, not at the event: look at the rc file.
- `far_box_defect.py merge` alone does not check code or host: use the join.
- worker.sh redoes a node whose r file exists (and so changes the sha after its bound began): only worker2.sh skips.
- Defect bound: 8 threads, 3.8 GiB; 2302 s on idle dh370, 2508 s dh610 at load 17-27, 4140 s at load 17-30.
- Node 0's old defect file d0.json came from older code and is refused by the join: dh370 reruns it.
- hc address: `nathans-macbook-air-m5-3/t5` (m5-3, not m3). `timeout 14 hc send ... "$(cat FILE)" </dev/null`.
- Times: `date -u` (shell clock is 8 h behind).
