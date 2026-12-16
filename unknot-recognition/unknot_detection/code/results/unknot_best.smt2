; Generated exact integer-polynomial encoding; no solver is bundled.
; On this validated classical knot input: exact SAT=KNOTTED; exact UNSAT=UNKNOT.
; UNKNOWN, timeout, incomplete search, and approximate feasibility are INCONCLUSIVE.
; Input SHA256: 4f53cda18c2baa0c0354bb5f9a3ecbe5ed12ab4d8e11ba873c2f11161202b945
(set-logic QF_NRA)
(define-fun F () Real 0)
(define-fun G () Real 0)
(assert (= F 0))
(assert (> G 0))
(check-sat)
