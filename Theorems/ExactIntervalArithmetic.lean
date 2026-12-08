namespace RiemannExactInterval

structure Iv where
  lo : Int
  hi : Int
  deriving Repr, DecidableEq

def mem (x : Int) (I : Iv) : Prop :=
  I.lo ≤ x ∧ x ≤ I.hi

def add (A B : Iv) : Iv :=
  { lo := A.lo + B.lo, hi := A.hi + B.hi }

def sub (A B : Iv) : Iv :=
  { lo := A.lo - B.hi, hi := A.hi - B.lo }

def mulNat (A : Iv) (c : Nat) : Iv :=
  { lo := A.lo * (c : Int), hi := A.hi * (c : Int) }

def mulPosScaled (A B : Iv) (S : Int) : Iv :=
  { lo := (A.lo * B.lo) / S,
    hi := (A.hi * B.hi + (S - 1)) / S }

theorem mem_add {x y : Int} {A B : Iv} (hx : mem x A) (hy : mem y B) :
    mem (x + y) (add A B) := by
  unfold mem add at *
  dsimp only
  constructor
  · omega
  · omega

theorem mem_sub {x y : Int} {A B : Iv} (hx : mem x A) (hy : mem y B) :
    mem (x - y) (sub A B) := by
  unfold mem sub at *
  dsimp only
  constructor
  · omega
  · omega

def scale : Int := 1000000000

def g1 : Iv := { lo := 23095700, hi := 23095720 }
def g2 : Iv := { lo := 246100,   hi := 246110 }
def g3 : Iv := { lo := 1650,     hi := 1660 }

def sigma1 : Iv := g1
def sigma2 : Iv := sub (mulNat g2 2) (mulPosScaled sigma1 g1 scale)

def lambda1 : Iv := sigma1
def lambda2 : Iv := sub (mulNat sigma1 2) sigma2

theorem lean4_replay_lambda1_pos : (0 : Int) < lambda1.lo := by
  unfold lambda1 sigma1 g1
  decide

theorem lean4_replay_lambda2_pos : (0 : Int) < lambda2.lo := by
  unfold lambda2 sigma2 g2 mulNat mulPosScaled sub sigma1 g1 scale
  decide

#print axioms mem_add
#print axioms mem_sub
#print axioms lean4_replay_lambda1_pos
#print axioms lean4_replay_lambda2_pos

end RiemannExactInterval
