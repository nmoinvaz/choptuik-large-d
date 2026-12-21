# P2b progress

- 2026-11-05 03:24 UTC: worktree feat/p2b-review created from origin/main 414905d; read AGENTS.md, B_chain.md 12-15,
  B8_constants.md, P2_review.md, PROOF_QUEUE P2; designing the second implementation of the LC bound algebra (mpmath.iv,
  own representation).
- 2026-11-05 03:55 UTC: p2b_series.py (exact formal series, Lemma F orders verified exactly), p2b_alg.py (weighted
  bounds with forward derivatives, mpmath.iv), p2b_lc.py (Lemma LC majorant) written; box mode closes (d0 3.63e6, Perron
  0.612); cell mode running. Certificate code and logs not opened.
- 2026-11-05 04:10 UTC: own numbers written down before opening the certificate: cells mode (primary) closes, d0 =
  6.59e5, theta 0.602 (Perron 0.595); box+crude_d+notesH (certificate-like) d0 = 3.576e6, h_SF = 3.13e7, h_Sp = 3.65e-8,
  theta 0.666; Lemma J theta = 0.163 (Perron 0.160). Logs/JSON in solver/proof/review_p2b. Next: open the certificate
  code/logs and compare.
- 2026-11-05 04:21 UTC: comparison started (certificate code and logs opened after d89f5ca). At the certificate
  constants, p2b box mode reproduces d0 (3.58623e6 vs 3.58631e6), V, S and beta on N0-Nb to <1%; differences located:
  atom enclosures over the box (cert ball arithmetic inflates e.g. tau_b x^2 coefficients x10.7), operator norms of C by
  column sums, exact rho2, H_F l_F factor, gamma_Na used at Ac (h_Sp), straight radial paths on L. Fixed in p2b:
  near-disc |x^2-1| bound (parallelogram law), straight paths on L.
- 2026-11-05 04:28 UTC: final own runs: cells closes (d0 6.549e5, theta 0.6022, h_SF 3.00e6, h_Sp 4.67e-9); at the
  certificate constants p2b confirms closure (all value ratios < 1, derivative ratios <= 1) and contraction (theta
  0.6205 cells, 0.6665 box). Step 2 started: F3/F5/F6/F7 code fixes applied; b5_label, b5_jump (x3), b7_ift rerun:
  eps_L, ln C_E (76.9143->76.9145, 76.9397->76.9399), n0 = e^89.75, C7 = e^67.838 unchanged at quoted precision; b8m_lc
  (F3) running.
- 2026-11-05 04:34 UTC: notes edited for F1-F7 (B_chain.md 2.3, 3.2, 13.1, 13.3, 13.4, 15; C_selection.md 13.1); atoms
  compared (centre equal; certificate box enclosures contain the sampled range, some much wider); run_p2b.sh written;
  waiting for the F3 rerun of b8m_lc.py, then b8m_lcj.py, mutations, report.
- 2026-11-05 04:42 UTC: F3 rerun of b8m_lc.py done: closes, h on F -0.04..-0.08% (h_SF 4.1211e7 -> 4.1179e7), d0
  3.5863e6 unchanged, Perron 0.70513, theta 0.73547 (quoted 0.7355 unchanged); identical to P2 p2_lc_fix. Running
  lipcheck, b8m_lcj, numcheck; report drafted (proof/P2b_review.md).
- 2026-11-05 04:53 UTC: reruns done: b8m_lc --lipcheck 0.7355, b8m_lcj theta 0.17593 (|Phi-| 2.001 -> 2.000),
  b8m_lc_numcheck all OK (continuation jump 1.19e-20 -> 1.40e-20, integration noise), P2 exact Perron on the new
  matrices OK. Final run_p2b.sh (mutations, J, comparisons, probes) running.
- 2026-11-05 05:03 UTC: final run_p2b.sh done (mutations caught, comparisons, probes, atoms); b5_label check unchanged,
  check_numbers --selftest 1043/1043; report proof/P2b_review.md complete. Commits from now on carry no Co-Authored-By
  line (rule change from the user via the coordinator).
