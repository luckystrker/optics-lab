/- Exact reference for planar geometry, light transfer, the eye and dielectric interfaces. -/
namespace Optics
open Std Lean.Grind
variable {R : Type} [Field R] [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R]
  [OrderedRing R]

/-- One transverse coordinate, in mm. Eye (e,h), object (x,z), plane at zero. -/
@[nospecialize] def project (e h x z : R) : R := (h*x - z*e) / (h-z)

/-- The signed area vanishes exactly at the computed intersection. -/
theorem ray_iff (e h x z p : R) (pos : z < h) :
    (x - p) * h = (e - p) * z ↔ p = project e h x z := by
  have nz : h - z ≠ 0 := by grind
  have eq : project e h x z * (h-z) = h*x-z*e := Field.div_mul_cancel nz
  constructor
  · intro col
    have same : p * (h-z) = project e h x z * (h-z) := by grind
    calc
      p = p * ((h-z) * (h-z)⁻¹) := by rw [Field.mul_inv_cancel nz]; grind
      _ = project e h x z := by
        rw [← Semiring.mul_assoc, same, Semiring.mul_assoc, Field.mul_inv_cancel nz]
        grind
  · intro hp
    grind

/-- An inclusive aperture test requiring no division. Apply independently to x and y. -/
def inside (e h x z radius : R) : Prop :=
  0 ≤ z ∧ z < h ∧ -(radius * (h-z)) ≤ h*x - z*e ∧ h*x - z*e ≤ radius * (h-z)

theorem inside_iff (e h x z radius : R) :
    inside e h x z radius ↔
      0 ≤ z ∧ z < h ∧ -radius ≤ project e h x z ∧ project e h x z ≤ radius := by
  unfold inside
  constructor <;> rintro ⟨hz, pos, a, b⟩ <;> refine ⟨hz, pos, ?_⟩
  all_goals
    have hp : 0 < h-z := by grind
    have eq : project e h x z * (h-z) = h*x-z*e := Field.div_mul_cancel (by grind)
    have lo := Field.IsOrdered.mul_le_mul_iff_of_pos_right
      (a := -radius) (b := project e h x z) hp
    have hi := Field.IsOrdered.mul_le_mul_iff_of_pos_right
      (a := project e h x z) (b := radius) hp
    grind

/-- Python fast path. Assuming outward enclosures of the signed double
    numerator and the scaled width, both decisive outcomes agree with the
    exact test. An overlapping pair of intervals needs the rational fallback. -/
theorem interval_filter (e h x z radius lo hi inner outer : R)
    (hz : 0 ≤ z) (pos : z < h)
    (a : lo ≤ 2*(h*x-z*e)) (b : 2*(h*x-z*e) ≤ hi)
    (c : inner ≤ 2*(radius*(h-z))) (d : 2*(radius*(h-z)) ≤ outer) :
    ((-inner ≤ lo ∧ hi ≤ inner) → inside e h x z radius) ∧
    ((outer < lo ∨ hi < -outer) → ¬ inside e h x z radius) := by
  unfold inside
  grind

/-- Necessary span if the left point must reach the rightmost eye and vice versa.
    Setting the two eye coordinates equal gives the single-eye bound. -/
theorem span (leftEye rightEye h left right z lo hi : R) (pos : z < h)
    (a : lo ≤ project rightEye h left z) (b : project leftEye h right z ≤ hi) :
    (h*(right-left) + z*(rightEye-leftEye))/(h-z) ≤ hi-lo := by
  have hp : 0 < h-z := by grind
  apply (Field.IsOrdered.mul_le_mul_iff_of_pos_right hp).mp
  have nz : h-z ≠ 0 := by grind
  rw [Field.div_mul_cancel nz]
  have aa := (Field.IsOrdered.mul_le_mul_iff_of_pos_right hp).mpr a
  have bb := (Field.IsOrdered.mul_le_mul_iff_of_pos_right hp).mpr b
  unfold project at aa bb
  rw [Field.div_mul_cancel nz] at aa bb
  grind

section
variable [DecidableLE R]
/-- Per-channel excess above the reference under pure addition. -/
@[nospecialize] def excess (b r : R) : R := if b ≤ r then 0 else b-r

theorem additive_minimum (b r : R) :
    (∀ l : R, 0 ≤ l → excess b r ≤ excess (b+l) r) ∧
    (0 ≤ excess r b ∧ b + excess r b = r + excess b r) := by
  unfold excess
  constructor
  · intro l pos
    split <;> split <;> grind
  · split <;> grind

/-- Neutral transmission is capped by the most restrictive non-dark channel. -/
@[nospecialize] def cap (b r : R) : R := if b ≤ 0 then 1 else r/b

theorem cap_iff (b r t : R) (hb : 0 ≤ b) (hr : 0 ≤ r) (ht : t ≤ 1) :
    t ≤ cap b r ↔ t*b ≤ r := by
  unfold cap
  split
  · have : b = 0 := by grind
    grind
  · have pos : 0 < b := by grind
    rw [← Field.IsOrdered.mul_le_mul_iff_of_pos_right pos (a := t) (b := r/b),
      Field.div_mul_cancel (by grind : b ≠ 0)]

def lower (a b : R) := if a ≤ b then a else b

theorem below_lower (t a b : R) : t ≤ lower a b ↔ t ≤ a ∧ t ≤ b := by
  unfold lower
  split <;> grind

structure RGB (R : Type) where
  red : R
  green : R
  blue : R

def Nonnegative (v : RGB R) : Prop := 0 ≤ v.red ∧ 0 ≤ v.green ∧ 0 ≤ v.blue

@[nospecialize] def mask (b r : RGB R) : R :=
  lower 1 (lower (cap b.red r.red) (lower (cap b.green r.green) (cap b.blue r.blue)))

def Feasible (b r : RGB R) (t : R) : Prop :=
  0 ≤ t ∧ t ≤ 1 ∧ t*b.red ≤ r.red ∧ t*b.green ≤ r.green ∧ t*b.blue ≤ r.blue

theorem feasible_iff (b r : RGB R) (hb : Nonnegative b) (hr : Nonnegative r) (t : R) :
    Feasible b r t ↔ 0 ≤ t ∧ t ≤ mask b r := by
  unfold Feasible mask
  simp only [below_lower]
  constructor
  · rintro ⟨pos, lim, a, c, d⟩
    exact ⟨pos, lim, (cap_iff _ _ t hb.1 hr.1 lim).mpr a,
      (cap_iff _ _ t hb.2.1 hr.2.1 lim).mpr c, (cap_iff _ _ t hb.2.2 hr.2.2 lim).mpr d⟩
  · rintro ⟨pos, lim, a, c, d⟩
    exact ⟨pos, lim, (cap_iff _ _ t hb.1 hr.1 lim).mp a,
      (cap_iff _ _ t hb.2.1 hr.2.1 lim).mp c, (cap_iff _ _ t hb.2.2 hr.2.2 lim).mp d⟩

theorem mask_optimal (b r : RGB R) (hb : Nonnegative b) (hr : Nonnegative r) :
    Feasible b r (mask b r) ∧ (∀ t, Feasible b r t → t ≤ mask b r) := by
  have zero : Feasible b r 0 := by
    unfold Feasible
    unfold Nonnegative at hr
    grind
  have pos := ((feasible_iff b r hb hr 0).mp zero).2
  exact ⟨(feasible_iff b r hb hr _).mpr ⟨pos, by grind⟩,
    fun t ht => ((feasible_iff b r hb hr t).mp ht).2⟩

end

theorem balance (b r t : R) (hb : 0 ≤ b) (pos : 0 ≤ t) (lim : t ≤ 1) (fits : t*b ≤ r) :
    0 ≤ t*b ∧ 0 ≤ (1-t)*b ∧ t*b + (1-t)*b = b ∧ 0 ≤ r-t*b ∧ t*b + (r-t*b) = r := by
  have pass := OrderedRing.mul_nonneg pos hb
  have absorb := OrderedRing.mul_nonneg (by grind : 0 ≤ 1-t) hb
  grind

/-- A screen pixel for a virtual on-axis point at axial depth d. -/
@[nospecialize] def pixel (eye screen d : R) : R := eye + (0-eye)*screen/d

theorem chief_ray (eye screen d : R) (hs : 0 < screen) :
    (pixel eye screen d - eye)/screen = (0-eye)/d := by
  have ns : screen ≠ 0 := by grind
  unfold pixel
  rw [Field.div_eq_mul_inv, Field.div_eq_mul_inv, Field.div_eq_mul_inv]
  have canc := Field.mul_inv_cancel ns
  grind

/-- A noncentral pupil ray has zero paraxial displacement only at its conjugate. -/
@[nospecialize] def displacement (u d focus : R) := u * (focus - 1000/d)

theorem sharp_iff (u d focus : R) (hu : u ≠ 0) :
    displacement u d focus = 0 ↔ focus = 1000/d := by
  unfold displacement
  have inv := Field.inv_mul_cancel hu
  constructor
  · intro h
    have := congrArg (fun x => u⁻¹ * x) h
    grind
  · intro eq
    grind

/-- A matched chief ray does not remove defocus away from the screen. -/
theorem matched_focus_iff (u d s : R) (hu : u ≠ 0) (hd : 0 < d) (hs : 0 < s) :
    displacement u s (1000/d) = 0 ↔ d = s := by
  rw [sharp_iff u s _ hu]
  have atD : (1000:R)/d * d = 1000 := Field.div_mul_cancel (by grind)
  have atS : (1000:R)/s * s = 1000 := Field.div_mul_cancel (by grind)
  constructor
  · intro eq
    rw [eq] at atD
    have same : ((1000:R)/s * d) * s = ((1000:R)/s * s) * s := by rw [atD, atS]
    have aux : ((1000:R)/s * s) * d = 1000 * s := by grind
    rw [atS] at aux
    grind
  · intro eq
    rw [eq]

/-- Vector model of the reflection in interface.reflect. -/
structure Vec (R : Type) where
  x : R
  y : R
  z : R

@[nospecialize] def dot (a b : Vec R) := a.x*b.x + a.y*b.y + a.z*b.z

@[nospecialize] def shift (d n : Vec R) (k : R) : Vec R :=
  ⟨d.x+k*n.x, d.y+k*n.y, d.z+k*n.z⟩

@[nospecialize] def bounce (d n : Vec R) := shift d n (-(2 * dot d n))

section
omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

theorem dot_shift (d n v : Vec R) (k : R) :
    dot (shift d n k) v = dot d v + k * dot n v := by
  unfold dot shift
  grind

theorem bounce_normal (d n : Vec R) (unit : dot n n = 1) :
    dot (bounce d n) n = -dot d n := by
  unfold bounce
  rw [dot_shift, unit]
  grind

theorem bounce_tangent (d n v : Vec R) (tangent : dot n v = 0) :
    dot (bounce d n) v = dot d v := by
  unfold bounce
  rw [dot_shift, tangent]
  grind

theorem bounce_norm (d n : Vec R) (unit : dot n n = 1) :
    dot (bounce d n) (bounce d n) = dot d d := by
  have symm (u v : Vec R) : dot u v = dot v u := by unfold dot; grind
  have h := bounce_normal d n unit
  have k := dot_shift d n (bounce d n) (-(2 * dot d n))
  rw [symm d (bounce d n), symm n (bounce d n), h] at k
  change dot (bounce d n) (bounce d n) = _ at k
  rw [k]
  unfold bounce
  rw [dot_shift, symm n d]
  grind

theorem bounce_twice (d n : Vec R) (unit : dot n n = 1) :
    bounce (bounce d n) n = d := by
  change shift (bounce d n) n (-(2 * dot (bounce d n) n)) = d
  rw [bounce_normal d n unit]
  unfold bounce shift
  cases d
  congr 1 <;> grind

end

/-- Signed sine in the plane of incidence. Indices must be positive. -/
@[nospecialize] def transmittedSin (a b s : R) := (a*s)/b

theorem snell (a b s : R) (hb : 0 < b) :
    transmittedSin a b s * b = a*s :=
  Field.div_mul_cancel (by grind)

/-- The discriminant equals the squared transmitted cosine scaled by b². -/
@[nospecialize] def discriminant (a b s : R) := b*b - (a*s)*(a*s)

theorem snell_normal (a b s c : R) (hb : 0 < b)
    (direction : transmittedSin a b s ^ 2 + c^2 = 1) :
    discriminant a b s = (b*c)^2 := by
  have eq := congrArg (fun x => x * b^2) direction
  have h := snell a b s hb
  unfold discriminant
  rw [← h]
  grind

theorem total_internal_reflection (a b s : R) (hb : 0 < b) (negative : discriminant a b s < 0) :
    ¬ ∃ c : R, transmittedSin a b s ^ 2 + c^2 = 1 := by
  rintro ⟨c,unit⟩
  rw [snell_normal a b s c hb unit] at negative
  have h : 0 ≤ (b*c)^2 := OrderedRing.sq_nonneg
  grind

theorem critical_normal (a b s c : R) (hb : 0 < b) (critical : discriminant a b s = 0)
    (direction : transmittedSin a b s ^ 2 + c^2 = 1) : c = 0 := by
  rw [snell_normal a b s c hb direction] at critical
  by_cases h : c = 0
  · exact h
  have pos : 0 < (b*c)^2 := by
    rw [Semiring.pow_two, OrderedRing.mul_pos_iff]
    have := OrderedRing.mul_pos_iff (a := b) (b := c)
    have := OrderedRing.mul_neg_of_pos_of_neg (a := b) (b := c)
    grind
  rw [critical] at pos
  grind

theorem forward_unique (t c d : R) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (a : t^2+c^2 = 1) (b : t^2+d^2 = 1) : c = d := by
  have diff : (c-d)*(c+d) = 0 := by grind
  by_cases same : c = d
  · exact same
  have ne : c-d ≠ 0 := by grind
  have h := congrArg (fun x => (c-d)⁻¹ * x) diff
  rw [← Semiring.mul_assoc, Field.inv_mul_cancel ne] at h
  grind

/-- Fresnel power for either polarization with positive optical admittances.
    The two terms are transmission and reflection respectively. -/
@[nospecialize] def powerT (x y : R) := (4*x*y)/((x+y)^2)

theorem fresnel_balance (x y : R) (hx : 0 < x) (hy : 0 < y) :
    0 ≤ powerT x y ∧ powerT x y ≤ 1 ∧
    powerT x y + (x-y)^2/((x+y)^2) = 1 := by
  have pos : 0 < (x+y)^2 := by
    rw [Semiring.pow_two]
    exact OrderedRing.mul_pos (by grind) (by grind)
  have nz : (x+y)^2 ≠ 0 := by
    intro h
    rw [h] at pos
    grind
  have sign : 0 < x*y := OrderedRing.mul_pos hx hy
  have sq : 0 ≤ (x-y)^2 := OrderedRing.sq_nonneg
  unfold powerT
  have tm : (4*x*y)/((x+y)^2)*((x+y)^2) = 4*x*y := Field.div_mul_cancel nz
  have rm : (x-y)^2/((x+y)^2)*((x+y)^2) = (x-y)^2 := Field.div_mul_cancel nz
  refine ⟨?_, ?_, ?_⟩
  · apply (Field.IsOrdered.mul_le_mul_iff_of_pos_right pos).mp
    rw [tm]
    grind
  · apply (Field.IsOrdered.mul_le_mul_iff_of_pos_right pos).mp
    rw [tm]
    grind
  · have eq : ((4*x*y)/((x+y)^2)+(x-y)^2/((x+y)^2))*((x+y)^2) = (x+y)^2 := by
      rw [Semiring.right_distrib, tm, rm]
      grind
    have := congrArg (fun z => z * ((x+y)^2)⁻¹) eq
    rw [Semiring.mul_assoc, Field.mul_inv_cancel nz] at this
    grind

theorem plate_balance (t : R) (lo : 0 ≤ t) (hi : t ≤ 1) :
    0 ≤ 1-t ∧ 0 ≤ t*(1-t) ∧ 0 ≤ t*t ∧ (1-t) + t*(1-t) + t*t = 1 := by
  have internal := OrderedRing.mul_nonneg lo (by grind : 0 ≤ 1-t)
  have direct := OrderedRing.mul_nonneg lo lo
  grind

/-- All incoherent round trips in a symmetric lossless plate, one polarization. -/
@[nospecialize] def plateTotal (t : R) := t/(2-t)

theorem plate_series (t : R) (lo : 0 ≤ t) (hi : t ≤ 1) :
    plateTotal t = t^2 + (1-t)^2 * plateTotal t ∧
    t^2 ≤ plateTotal t ∧ plateTotal t ≤ 1 := by
  have pos : 0 < 2-t := by grind
  have eq : plateTotal t * (2-t) = t := Field.div_mul_cancel (by grind)
  have nonneg : 0 ≤ plateTotal t := by
    apply (Field.IsOrdered.mul_le_mul_iff_of_pos_right pos).mp
    rw [eq]
    grind
  have balance : plateTotal t = t^2 + (1-t)^2 * plateTotal t := by
    have mul := congrArg (fun x => x*t) eq
    grind
  have returned := OrderedRing.mul_nonneg (show 0 ≤ (1-t)^2 from OrderedRing.sq_nonneg)
    nonneg
  refine ⟨balance, by grind, ?_⟩
  apply (Field.IsOrdered.mul_le_mul_iff_of_pos_right pos).mp
  rw [eq]
  grind

/-- A weighted sum of squared affine ray intercepts has coefficients a, b, c.
    This also covers a piston-subtracted wavefront with the same quadratic form. -/
theorem axial_minimum (a b c z : R) (pos : 0 < c) :
    a + 2*b*(-b/c) + c*(-b/c)^2 ≤ a + 2*b*z + c*z^2 := by
  have eq : -b/c*c = -b := Field.div_mul_cancel (by grind)
  have gap : a + 2*b*z + c*z^2 - (a + 2*b*(-b/c) + c*(-b/c)^2) =
      c*(z-(-b/c))^2 := by grind
  have sq : 0 ≤ (z-(-b/c))^2 := OrderedRing.sq_nonneg
  have nn := OrderedRing.mul_nonneg (by grind : 0 ≤ c) sq
  grind

/-- The exit hyperboloid in the exact-focus fixture gives constant optical path.
    d is the nonnegative distance from the sampled point to the focus. -/
theorem conic_focus (f n z r2 d : R) (shape : r2 = -2*f*(n-1)*z+(n^2-1)*z^2)
    (distance : d^2 = (f-z)^2+r2) (forward : 0 < f-n*z) (hd : 0 ≤ d) :
    n*z+d = f := by
  have product : (d-(f-n*z)) * (d+(f-n*z)) = 0 := by grind
  have nz : d+(f-n*z) ≠ 0 := by grind
  have mul := congrArg (fun x => x * (d+(f-n*z))⁻¹) product
  rw [Semiring.mul_assoc, Field.mul_inv_cancel nz] at mul
  grind

/-- Complementary bars have extrema symmetric around their positive mean. -/
theorem bar_modulation (m c : R) (pos : 0 < m) :
    (m*(1+c)-m*(1-c))/(m*(1+c)+m*(1-c)) = c := by
  have denom : m*(1+c)+m*(1-c) = 2*m := by grind
  have numer : m*(1+c)-m*(1-c) = c*(2*m) := by grind
  have nz : 2*m ≠ 0 := by grind
  rw [denom, numer, Field.div_eq_mul_inv, Semiring.mul_assoc, Field.mul_inv_cancel nz]
  grind

variable {K : Type} [Field K]

/-- The coherent zero and two equal first orders give a constant plus
    first and second cosines. x is the cosine of grating phase. -/
theorem grating_orders (d b x c s : K) (unit : c^2+s^2 = 1) :
    (d+2*b*x*c)^2 + (2*b*x*s)^2 =
    (d^2+2*b^2) + (4*d*b*c)*x + (2*b^2)*(2*x^2-1) := by
  grind

/-- At opposite bar centres the intensities have equal even parts.
    A quadrature phase (c=0) eliminates the difference even with power
    in the second harmonic. -/
theorem grating_centres (d b c s : K) :
    ((d+2*b*c)^2+(2*b*s)^2) - ((d-2*b*c)^2+(-2*b*s)^2) =
    8*d*b*c := by
  grind

/-- Squared modulus after a complex transfer factor. -/
theorem wave_modulus (x y c s : K) :
    (x*c-y*s)^2 + (x*s+y*c)^2 = (x^2+y^2)*(c^2+s^2) := by
  grind

/-- A unit-modulus propagating mode preserves squared amplitude. -/
theorem wave_phase (x y c s : K) (unit : c^2+s^2 = 1) :
    (x*c-y*s)^2 + (x*s+y*c)^2 = x^2+y^2 := by
  rw [wave_modulus, unit]
  grind

/-- Parseval scaling for a single unnormalized two-point DFT butterfly. -/
theorem wave_butterfly (x y u v : K) :
    (x+u)^2 + (y+v)^2 + (x-u)^2 + (y-v)^2 =
    2 * (x^2+y^2+u^2+v^2) := by
  grind

/-- A deterministic Jones pair lies on the fully polarized Stokes cone. -/
theorem stokes_pure (a b c d : K) :
    (a^2+b^2+c^2+d^2)^2 =
    (a^2+b^2-(c^2+d^2))^2 + (2*(a*c+b*d))^2 + (2*(a*d-b*c))^2 := by
  grind

/-- A lossless propagating film conserves the real field-dual flux.
    The dual (u + i v) is divided by the positive real layer admittance. -/
theorem film_flux (a b u v c s : K) (unit : c^2+s^2 = 1) :
    (c*a+s*v)*(c*u+s*b) + (c*b-s*u)*(c*v-s*a) = a*u+b*v := by
  have eq : (c*a+s*v)*(c*u+s*b) + (c*b-s*u)*(c*v-s*a) =
      (c^2+s^2)*(a*u+b*v) := by grind
  rw [eq, unit]
  grind

/-- Zero of the normal-incidence quarter-wave reflection formula. -/
theorem quarter_match (a b n : K) (nz : a*b+n^2 ≠ 0) :
    (a*b-n^2)/(a*b+n^2) = 0 ↔ n^2 = a*b := by
  have eq : (a*b-n^2)/(a*b+n^2)*(a*b+n^2) = a*b-n^2 := Field.div_mul_cancel nz
  constructor
  · intro h
    rw [h] at eq
    grind
  · intro h
    have zero : a*b-n^2 = 0 := by grind
    rw [zero, Field.div_eq_mul_inv]
    grind

end Optics
