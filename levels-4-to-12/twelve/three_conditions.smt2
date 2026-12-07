; QF_NRA cross-check of the three strict scalar inequalities on page 4.
; N and D are the numerator and denominator of eta. NL/D = L, NB/DB = B.
(set-logic QF_NRA)
(declare-const g Real)
(declare-const x Real)
(declare-const u Real)
(define-fun J () Real (+ 1 x))
(assert (and (> g 0) (< g 1) (> x 0) (< x 1) (> u 0) (< (* J u) 1)))
(assert (< (+ (* 2 x x) x) (+ 1 g)))
(define-fun N () Real (- 1 (* J u)))
(define-fun D () Real (+ 1 (* g u)))
(define-fun NL () Real (* J (- (* 2 D) N)))
(define-fun NB () Real (+ (* 2 g D) (* J (- 1 g) N)))
(define-fun DB () Real (* 2 g J (- D N)))
; (U-L) * (1-u) * D
(assert (> (- (* D D) (* NL (- 1 u))) 0))
; T(U) * (1-u) * DB
(assert (> (- (* (- D (* J (- 1 u))) NB)
               (* u (+ D (* g (- 1 u))) DB)) 0))
; C(L) * 2*g*D
(assert (> (- (* x (+ (* 2 g (+ D (* u (+ NL (* g D))))) (* 2 D)))
               (* (- NL D) (- 2 (* (- 1 g) J)))) 0))
(check-sat)
