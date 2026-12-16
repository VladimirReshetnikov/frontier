; Generated exact integer-polynomial encoding; no solver is bundled.
; On this validated classical knot input: exact SAT=KNOTTED; exact UNSAT=UNKNOT.
; UNKNOWN, timeout, incomplete search, and approximate feasibility are INCONCLUSIVE.
; Input SHA256: 2b965b97c8992499d823a0c7632631343f32d8e4b3189cf84ec0da556bebfc64
(set-logic QF_NRA)
(declare-fun a1_x () Real)
(declare-fun a1_y () Real)
(declare-fun a1_z () Real)
(define-fun pow_0_1 () Real (* a1_x a1_x))
(define-fun pow_0_2 () Real (* pow_0_1 pow_0_1))
(define-fun pow_1_1 () Real (* a1_y a1_y))
(define-fun pow_1_2 () Real (* pow_1_1 pow_1_1))
(define-fun pow_2_1 () Real (* a1_z a1_z))
(define-fun pow_2_2 () Real (* pow_2_1 pow_2_1))
(define-fun F () Real (+ 3 (* (- 4) pow_2_1) (* 4 a1_z pow_2_1) (* (- 3) pow_2_2) (* (- 8) a1_z pow_2_2) (* 8 pow_2_1 pow_2_2) (* 12 pow_1_1 a1_z) (* (- 2) pow_1_1 pow_2_1) (* (- 8) pow_1_1 a1_z pow_2_1) (* 16 pow_1_1 pow_2_2) pow_1_2 (* 8 pow_1_2 pow_2_1) (* 12 pow_0_1 a1_z) (* (- 2) pow_0_1 pow_2_1) (* (- 8) pow_0_1 a1_z pow_2_1) (* 16 pow_0_1 pow_2_2) (* 2 pow_0_1 pow_1_1) (* 16 pow_0_1 pow_1_1 pow_2_1) pow_0_2 (* 8 pow_0_2 pow_2_1)))
(define-fun G () Real (+ pow_1_1 pow_0_1))
(assert (= F 0))
(assert (> G 0))
(check-sat)
