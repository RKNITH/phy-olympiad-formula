# 🏆 Physics Olympiad — Complete Reference Guide (Class 12 / IPhO Level)

> **Comprehensive theory, derivations, and 2000+ formulas for Physics Olympiad preparation**  
> Covers: Mechanics · Thermodynamics · Waves · Electromagnetism · Optics · Modern Physics · Relativity · Astrophysics

---

## 📚 Table of Contents

1. [Classical Mechanics](#1-classical-mechanics)
2. [Rotational Mechanics](#2-rotational-mechanics)
3. [Gravitation](#3-gravitation)
4. [Fluid Mechanics](#4-fluid-mechanics)
5. [Simple Harmonic Motion & Oscillations](#5-simple-harmonic-motion--oscillations)
6. [Waves & Sound](#6-waves--sound)
7. [Thermodynamics & Kinetic Theory](#7-thermodynamics--kinetic-theory)
8. [Electrostatics](#8-electrostatics)
9. [Current Electricity](#9-current-electricity)
10. [Magnetism & Magnetic Effects of Current](#10-magnetism--magnetic-effects-of-current)
11. [Electromagnetic Induction](#11-electromagnetic-induction)
12. [Alternating Current](#12-alternating-current)
13. [Electromagnetic Waves](#13-electromagnetic-waves)
14. [Ray Optics & Optical Instruments](#14-ray-optics--optical-instruments)
15. [Wave Optics](#15-wave-optics)
16. [Modern Physics & Photoelectric Effect](#16-modern-physics--photoelectric-effect)
17. [Atomic Structure & Bohr Model](#17-atomic-structure--bohr-model)
18. [Nuclear Physics](#18-nuclear-physics)
19. [Semiconductor Physics](#19-semiconductor-physics)
20. [Special Theory of Relativity](#20-special-theory-of-relativity)
21. [Astrophysics & Cosmology](#21-astrophysics--cosmology)
22. [Dimensional Analysis & Mathematical Tools](#22-dimensional-analysis--mathematical-tools)
23. [Advanced Mechanics (Lagrangian & Hamiltonian)](#23-advanced-mechanics-lagrangian--hamiltonian)
24. [Plasma Physics & MHD Basics](#24-plasma-physics--mhd-basics)
25. [Physical Constants & Conversion Factors](#25-physical-constants--conversion-factors)

---

# 1. Classical Mechanics

## 1.1 Kinematics

### Basic Equations of Motion (Uniform Acceleration)

```
v = u + at
s = ut + ½at²
v² = u² + 2as
s_n = u + a(2n-1)/2        [distance in nth second]
```

### Vector Kinematics

```
r⃗(t) = x(t)î + y(t)ĵ + z(t)k̂
v⃗ = dr⃗/dt
a⃗ = dv⃗/dt = d²r⃗/dt²
```

### Relative Motion

```
v⃗_AB = v⃗_A - v⃗_B
a⃗_AB = a⃗_A - a⃗_B
r⃗_AB = r⃗_A - r⃗_B
```

### Projectile Motion

```
x = v₀cosθ · t
y = v₀sinθ · t - ½gt²
v_x = v₀cosθ                    [constant]
v_y = v₀sinθ - gt
T = 2v₀sinθ/g                   [time of flight]
R = v₀²sin2θ/g                  [range]
H = v₀²sin²θ/2g                 [maximum height]
R_max = v₀²/g                   [at θ = 45°]
y = x·tanθ - gx²/(2v₀²cos²θ)   [trajectory equation]
Speed at any point: v = √(v_x² + v_y²)
Angle at any point: α = arctan(v_y/v_x)
```

### Projectile on Inclined Plane

```
Along incline:    s_x = v₀cosα·t - ½g·sinβ·t²
Perpendicular:    s_y = v₀sinα·t - ½g·cosβ·t²
Time of flight:   T = 2v₀sinα/(g·cosβ)
Range on incline: R = 2v₀²sinα·cos(α+β)/(g·cos²β)
Maximum range:    R_max = v₀²/[g(1+sinβ)]     [at α = π/4 - β/2]
```

### Circular Motion

```
ω = dθ/dt                        [angular velocity]
α = dω/dt                        [angular acceleration]
v = ωr
a_c = v²/r = ω²r                [centripetal acceleration]
a_t = αr                         [tangential acceleration]
a_net = √(a_c² + a_t²)
θ = ω₀t + ½αt²
ω = ω₀ + αt
ω² = ω₀² + 2αθ
Period: T = 2π/ω = 2πr/v
Frequency: f = 1/T = ω/2π
```

### Non-Uniform Circular Motion

```
a⃗ = (v²/r)r̂ + (dv/dt)θ̂
Net force = √(F_c² + F_t²)
tan(angle with radius) = F_t/F_c = (r·α)/(ω²r) = α/ω²
```

## 1.2 Newton's Laws of Motion

### Newton's First Law (Inertia)
A body at rest or in uniform motion remains so unless acted upon by a net external force.

### Newton's Second Law

```
F⃗_net = ma⃗ = dp⃗/dt
F_x = ma_x,  F_y = ma_y,  F_z = ma_z
Impulse: J⃗ = ∫F⃗dt = Δp⃗
```

### Newton's Third Law

```
F⃗_AB = -F⃗_BA
```

### Equation of Motion with Variable Mass (Rocket)

```
F_ext + v_rel·(dm/dt) = m·(dv/dt)
Thrust force: F_thrust = -v_rel·(dm/dt)
Rocket equation: m·dv = -v_rel·dm
v_f - v_i = v_rel·ln(m_i/m_f)         [Tsiolkovsky equation]
v_f = v_i + v_rel·ln(m_i/m_f) - g·t   [with gravity]
```

### Momentum

```
p⃗ = mv⃗
F⃗_net = dp⃗/dt
Impulse-momentum: J⃗ = Δp⃗ = F⃗_avg·Δt
Conservation: Σp⃗_initial = Σp⃗_final   [when F_ext = 0]
```

## 1.3 Work, Energy & Power

### Work

```
W = F⃗·d⃗ = Fd·cosθ
W = ∫F⃗·dr⃗                       [variable force]
W_gravity = mgh (downward displacement h)
W_spring = -½kx²                 [done by spring on object]
W_net = ΔKE                      [Work-Energy Theorem]
```

### Kinetic Energy

```
KE = ½mv²
KE = p²/2m
Relativistic KE = (γ-1)mc²
```

### Potential Energy

```
Gravitational: U = mgh
Spring: U = ½kx²
General: F = -dU/dx  (in 1D)
F⃗ = -∇U              (in 3D)
Conservative force: ∮F⃗·dr⃗ = 0
```

### Conservation of Mechanical Energy

```
KE + PE = constant   (no non-conservative forces)
ΔKE + ΔPE = W_nc     (with non-conservative forces)
½mv₁² + mgh₁ = ½mv₂² + mgh₂
```

### Power

```
P = W/t = F⃗·v⃗ = Fv·cosθ
P_avg = ΔW/Δt
Instantaneous P = F⃗·v⃗
```

### Elastic Potential Energy (Spring)

```
F = -kx                          [Hooke's Law]
U = ½kx²
ω = √(k/m)                      [angular freq of spring-mass]
T = 2π√(m/k)
```

## 1.4 Collisions

### Types of Collisions

```
Elastic:    KE conserved + momentum conserved
Inelastic:  momentum conserved, KE not conserved
Perfectly inelastic: objects stick together
```

### 1D Elastic Collision

```
v₁' = ((m₁-m₂)v₁ + 2m₂v₂)/(m₁+m₂)
v₂' = ((m₂-m₁)v₂ + 2m₁v₁)/(m₁+m₂)
Special case (m₁=m₂): v₁' = v₂,  v₂' = v₁   [exchange velocities]
Special case (m₂>>m₁, m₂ at rest): v₁' ≈ -v₁, v₂' ≈ 0
Special case (m₁>>m₂, m₂ at rest): v₁' ≈ v₁, v₂' ≈ 2v₁
Relative velocity reverses: v₁'-v₂' = -(v₁-v₂)
```

### 1D Perfectly Inelastic Collision

```
(m₁+m₂)v_f = m₁v₁ + m₂v₂
v_f = (m₁v₁ + m₂v₂)/(m₁+m₂)
ΔKE = -m₁m₂(v₁-v₂)²/[2(m₁+m₂)]
```

### Coefficient of Restitution

```
e = (v₂'-v₁')/(v₁-v₂) = relative velocity of separation / relative velocity of approach
e = 1 : perfectly elastic
e = 0 : perfectly inelastic
0 < e < 1 : partially elastic
```

### 2D Collision (Glancing)

```
m₁v₁ = m₁v₁'cosθ₁ + m₂v₂'cosθ₂   [x-momentum]
0 = m₁v₁'sinθ₁ - m₂v₂'sinθ₂       [y-momentum]
For elastic: ½m₁v₁² = ½m₁v₁'² + ½m₂v₂'²
```

### Center of Mass

```
r⃗_cm = (Σmᵢr⃗ᵢ)/(Σmᵢ)
x_cm = (Σmᵢxᵢ)/M
v⃗_cm = (Σmᵢv⃗ᵢ)/M = p⃗_total/M
a⃗_cm = F⃗_net_external/M
p⃗_cm = Mv⃗_cm
KE_total = KE_cm + KE_relative
```

### Continuous Distribution CM

```
x_cm = (1/M)∫x·dm
For uniform rod: x_cm = L/2
For uniform triangle: x_cm = h/3 from base
For semicircle (arc): y_cm = 2R/π
For semicircular disc: y_cm = 4R/3π
For hemisphere: y_cm = 3R/8
For cone: y_cm = h/4 from base
```

## 1.5 Friction

### Types and Formulas

```
Static friction:    f_s ≤ μ_s·N
Kinetic friction:   f_k = μ_k·N
Rolling friction:   f_r = μ_r·N
μ_k < μ_s (always)
Angle of friction: tan(λ) = μ_s
Angle of repose: tan(θ) = μ_s   [on incline, object just begins to slide]
```

### Friction on Incline

```
Normal force: N = mg·cosθ
Friction force: f = μ·mg·cosθ
Net force (down): F = mg·sinθ - μ·mg·cosθ = mg(sinθ - μcosθ)
Acceleration: a = g(sinθ - μcosθ)
Condition for sliding: tanθ > μ
```

## 1.6 Constraint Motion

### Atwood Machine

```
a = (m₁-m₂)g/(m₁+m₂)
T = 2m₁m₂g/(m₁+m₂)
```

### Pulley Systems

```
For ideal pulley (massless, frictionless):
Tension same throughout rope
Power input = Power output
```

### String Constraint

```
If string is inextensible: v₁+v₂ = 0 (relative to pulley)
For multiple pulleys, count string segments
```

---

# 2. Rotational Mechanics

## 2.1 Torque & Angular Momentum

### Torque

```
τ⃗ = r⃗ × F⃗
|τ| = rF·sinθ = F·d   (d = perpendicular distance)
τ_net = Iα
```

### Angular Momentum

```
L⃗ = r⃗ × p⃗ = Iω⃗
|L| = mvr·sinθ = Iω
dL⃗/dt = τ⃗_net
Conservation: L = constant when τ_net = 0
```

### Torque and Angular Momentum (System)

```
τ_net_ext = dL_total/dt
L_orbital + L_spin = L_total
L_cm = Mv_cm × r_cm
L_spin = Iω (about cm)
```

## 2.2 Moment of Inertia

### Definition

```
I = Σmᵢrᵢ²     (discrete)
I = ∫r²dm       (continuous)
```

### Parallel Axis Theorem

```
I = I_cm + Md²
(I_cm = MI about axis through CM, d = distance between axes)
```

### Perpendicular Axis Theorem (Plane Lamina)

```
I_z = I_x + I_y
(only valid for 2D flat objects)
```

### Standard Moments of Inertia

```
Thin rod (center):        I = ML²/12
Thin rod (end):           I = ML²/3
Ring (center):            I = MR²
Ring (diameter):          I = MR²/2
Disc (center):            I = MR²/2
Disc (diameter):          I = MR²/4
Hollow cylinder (axis):   I = MR²
Solid cylinder (axis):    I = MR²/2
Hollow sphere (diameter): I = 2MR²/3
Solid sphere (diameter):  I = 2MR²/5
Rectangular plate (cm):   I = M(a²+b²)/12
Square plate (cm):        I = Ma²/6
Equilateral triangle (cm):I = Ma²/12
Thin spherical shell:     I = 2MR²/3
Ellipse about minor axis: I = Ma²/4
```

## 2.3 Rotational Kinetic Energy

```
KE_rot = ½Iω²
KE_total = ½Mv_cm² + ½I_cm·ω²     [rolling body]
Rolling without slipping: v_cm = Rω
Rolling acceleration:  a = F_net/(M + I/R²) = gsinθ/(1 + I/MR²)  [on incline]
```

### Rolling Without Slipping (Down Incline)

```
a = gsinθ/(1 + I/MR²)
For solid cylinder: a = 2gsinθ/3
For hollow cylinder: a = gsinθ/2
For solid sphere: a = 5gsinθ/7
For hollow sphere: a = 3gsinθ/5
For ring: a = gsinθ/2
```

## 2.4 Gyroscope & Precession

```
Precession angular velocity: Ω = τ/L = τ/(Iω)
Ω = MgR/(Iω)                [gyroscope]
dL⃗/dt = τ⃗
Nutation frequency: f_n = √(τ²+L²ω_n²)/L
```

---

# 3. Gravitation

## 3.1 Newton's Law of Gravitation

```
F = GMm/r²
g = GM/R²                    [on surface]
g_h = GM/(R+h)²             [at height h]
g_h ≈ g(1 - 2h/R)          [for h << R]
g_d = g(1 - d/R)            [at depth d]
g_d = 4πGρr/3               [at distance r from center, inside uniform sphere]
g at poles > g at equator    [due to Earth's rotation and shape]
g_eff = g - ω²Rcosφ         [effective g at latitude φ, ignoring shape]
g_equator = g - ω²R
```

### Variation with Latitude

```
g_φ = g - ω²R·cos²φ
g_pole = g
g_equator = g - ω²R
```

## 3.2 Gravitational Field & Potential

### Gravitational Field

```
E��_g = -GM/r² r̂             [due to point mass]
E_g inside shell = 0
E_g outside shell = GM/r²
E_g inside solid sphere = GMr/R³
```

### Gravitational Potential

```
V = -GM/r                   [due to point mass, at distance r]
V_surface = -GM/R
V inside shell = -GM/R      [constant, equal to surface value]
V inside solid sphere = -GM(3R²-r²)/(2R³)
V at center of sphere = -3GM/(2R)
```

### Gravitational Potential Energy

```
U = -GMm/r
ΔU = GMm(1/r₁ - 1/r₂)     [moving from r₁ to r₂]
U_surface = -GMm/R
```

## 3.3 Orbital Mechanics

### Circular Orbit

```
v_orbital = √(GM/r)
T = 2πr/v = 2π√(r³/GM)
KE = GMm/2r = -U/2
PE = -GMm/r
E_total = -GMm/2r = -KE
Binding energy = GMm/2r
```

### Escape Velocity

```
v_e = √(2GM/R) = √(2gR)
v_e = √2 · v_orbital (at surface)
v_e (Earth) ≈ 11.2 km/s
```

### Kepler's Laws

```
1st Law: Orbit is an ellipse with Sun at one focus
2nd Law: dA/dt = L/2m = constant (equal areas in equal time)
3rd Law: T² ∝ a³  →  T²/a³ = 4π²/GM = constant
```

### Elliptical Orbits

```
Semi-major axis: a
Semi-minor axis: b
Eccentricity: e = c/a = √(1-b²/a²)
r_perihelion = a(1-e)
r_aphelion = a(1+e)
v_perihelion = √(GM(1+e)/[a(1-e)])
v_aphelion = √(GM(1-e)/[a(1+e)])
v_p·r_p = v_a·r_a  [conservation of angular momentum]
E_total = -GMm/2a   [depends only on semi-major axis]
T = 2π√(a³/GM)
L = m√(GMa(1-e²))
```

### Satellite Motion

```
Orbital velocity at height h: v = √(gR²/(R+h))
Time period: T = 2π(R+h)/v = 2π√((R+h)³/GM)
Geostationary orbit: T = 24 h, r_geo ≈ 42,164 km from center
Height of geostationary: h ≈ 35,786 km
```

## 3.4 Tidal Forces

```
Tidal acceleration: a_tidal ≈ 2GMd/r³
(M = tidal body mass, d = separation within object, r = distance to tidal body)
Roche limit: r_Roche = R_M(2M_planet/M_satellite)^(1/3)
```

---

# 4. Fluid Mechanics

## 4.1 Hydrostatics

### Pressure

```
P = F/A
P = P₀ + ρgh                [pressure at depth h]
Pascal's Law: pressure applied to enclosed fluid transmitted equally
ΔP = ρgΔh
Gauge pressure = P - P_atm = ρgh
```

### Buoyancy & Archimedes' Principle

```
F_buoyant = ρ_fluid · V_submerged · g
Condition for floating: ρ_object < ρ_fluid
For floating: V_submerged/V_total = ρ_object/ρ_fluid
Apparent weight = W - F_b = (ρ_obj - ρ_fluid)Vg
```

### Surface Tension

```
Surface tension: γ = F/L  [force per unit length]
Excess pressure inside bubble: ΔP = 4γ/R  [soap bubble, 2 surfaces]
Excess pressure inside drop:   ΔP = 2γ/R  [1 surface]
Excess pressure inside cavity: ΔP = 2γ/R
Capillary rise: h = 2γcosθ/(ρgr)
Work in blowing bubble: W = 8πR²γ
Energy stored in film: U = 2γA
```

### Viscosity

```
Viscous force (Newton): F = ηA(dv/dy)
η = dynamic viscosity [Pa·s]
ν = η/ρ = kinematic viscosity [m²/s]
Poiseuille's Law: Q = πR⁴ΔP/(8ηL)
Volume flux: Q = πr⁴(P₁-P₂)/(8ηl)
Terminal velocity: v_t = 2r²(ρ-ρ_f)g/(9η)    [Stokes' Law]
Stokes drag: F = 6πηrv
Reynolds number: Re = ρvL/η
```

## 4.2 Fluid Dynamics

### Continuity Equation

```
A₁v₁ = A₂v₂            [incompressible fluid]
ρ₁A₁v₁ = ρ₂A₂v₂        [compressible fluid]
∂ρ/∂t + ∇·(ρv⃗) = 0    [continuity equation, general]
```

### Bernoulli's Equation

```
P + ½ρv² + ρgh = constant  [along streamline]
P₁ + ½ρv₁² + ρgh₁ = P₂ + ½ρv₂² + ρgh₂
Dynamic pressure: ½ρv²
Static pressure: P
Hydrostatic pressure: ρgh
Total pressure (stagnation): P_0 = P + ½ρv²
```

### Applications of Bernoulli

```
Torricelli's theorem: v = √(2gh)        [efflux from hole at depth h]
Pitot tube: v = √(2ΔP/ρ)
Venturi meter: Q = A₁A₂√(2ΔP/ρ(A₁²-A₂²))
Lift on wing: ΔP = ½ρ(v₂²-v₁²)
```

---

# 5. Simple Harmonic Motion & Oscillations

## 5.1 SHM Basics

### Defining Equation

```
d²x/dt² = -ω²x
x(t) = A·cos(ωt + φ)
v(t) = -Aω·sin(ωt + φ)
a(t) = -Aω²·cos(ωt + φ) = -ω²x
```

### Energy in SHM

```
KE = ½mω²(A²-x²) = ½m(v_max² - ω²x²)
PE = ½mω²x²
E_total = ½mω²A² = ½kA²
v = ω√(A²-x²)
v_max = Aω  [at x=0]
a_max = Aω² [at x=±A]
```

### Period and Frequency

```
T = 2π/ω
f = ω/2π
ω = √(k/m) for spring
ω = √(g/L) for simple pendulum
```

## 5.2 Types of Oscillators

### Spring-Mass System

```
T = 2π√(m/k)
ω = √(k/m)
Springs in series: 1/k_eff = 1/k₁ + 1/k₂
Springs in parallel: k_eff = k₁ + k₂
```

### Simple Pendulum

```
T = 2π√(L/g)             [for small angles θ << 1]
T = 2π√(L/g_eff)         [on accelerating platform]
Exact: T = 2π√(L/g)[1 + (1/16)θ₀² + (11/3072)θ₀⁴ + ...]
For large angle: T ≈ 2π√(L/g)(1 + θ₀²/16)
```

### Physical Pendulum (Compound Pendulum)

```
T = 2π√(I/Mgd)           [I = MI about pivot, d = dist CM to pivot]
T_min when d = √(I_cm/M) = k_g [radius of gyration]
T_min = 2π√(2k_g/g) = 2π√(2I_cm/Mgk_g... hmm]
For minimum T: d = k_g,  T_min = 2π√(2k_g/g)
```

### Torsional Pendulum

```
τ = -Cθ                  [C = torsional constant]
T = 2π√(I/C)
ω = √(C/I)
```

### LC Oscillator

```
q(t) = q₀·cos(ωt + φ)
ω = 1/√(LC)
T = 2π√(LC)
```

## 5.3 Damped Oscillations

```
d²x/dt² + 2βdx/dt + ω₀²x = 0    [β = damping coefficient]
x(t) = Ae^(-βt)cos(ω't + φ)
ω' = √(ω₀² - β²)                 [damped angular frequency]
Under-damped: β < ω₀
Critical damped: β = ω₀
Over-damped: β > ω₀
Quality factor: Q = ω₀/2β = ω₀m/b
Energy: E(t) = E₀e^(-2βt)
```

## 5.4 Forced Oscillations & Resonance

```
d²x/dt² + 2βdx/dt + ω₀²x = (F₀/m)cos(ωt)
Amplitude: A = (F₀/m)/√((ω₀²-ω²)² + 4β²ω²)
Phase lag: δ = arctan(2βω/(ω₀²-ω²))
Resonance: ω_res = √(ω₀²-2β²)
A_max = F₀/(2mβ√(ω₀²-β²))
Power at resonance: P_avg = F₀²/(4mβ)
Bandwidth: Δω = 2β
Q = ω₀/Δω = ω₀/2β
```

## 5.5 Coupled Oscillations

### Two Coupled Oscillators

```
Normal mode 1 (symmetric): ω₁ = √(k/m)
Normal mode 2 (anti-symmetric): ω₂ = √((k+2k')/m)
Beat frequency: ω_beat = ω₂ - ω₁
Energy transfer period: T_transfer = 2π/(ω₂-ω₁)
```

---

# 6. Waves & Sound

## 6.1 Wave Basics

### Wave Equation

```
y(x,t) = A·sin(kx - ωt + φ)     [progressive wave, +x direction]
y(x,t) = A·sin(kx + ωt + φ)     [progressive wave, -x direction]
∂²y/∂t² = v²·∂²y/∂x²            [wave equation]
Wave speed: v = ω/k = fλ
Wave number: k = 2π/λ
Angular frequency: ω = 2πf
Period: T = 1/f = λ/v
```

### Energy in Waves

```
Energy per unit length: E/L = ½μω²A²
Power: P = ½μω²A²v
Intensity: I = P/A = ½ρω²A²v
I ∝ A²  and  I ∝ f²
For spherical wave: I = P/(4πr²)  [I ∝ 1/r²]
```

### Superposition

```
y = y₁ + y₂                     [principle of superposition]
Constructive interference: path diff = nλ, n = 0,1,2...
Destructive interference: path diff = (n+½)λ
```

## 6.2 Standing Waves

### String Fixed at Both Ends

```
y = 2A·sin(kx)·cos(ωt)
Allowed wavelengths: λ_n = 2L/n
Frequencies: f_n = nv/2L = n/(2L)·√(T/μ)
Fundamental: f₁ = v/2L
Harmonics: f_n = n·f₁
Wave speed on string: v = √(T/μ)   [T = tension, μ = linear density]
```

### String Fixed at One End

```
λ_n = 4L/(2n-1),  n = 1,2,3...
f_n = (2n-1)v/4L
Only odd harmonics present
```

### Organ Pipes

```
Open pipe (both ends open):
  λ_n = 2L/n
  f_n = nv/2L    [all harmonics]

Closed pipe (one end closed):
  λ_n = 4L/(2n-1)
  f_n = (2n-1)v/4L   [only odd harmonics]
  End correction: L_eff = L + 0.6r  [r = radius]
```

## 6.3 Sound Waves

### Speed of Sound

```
v = √(B/ρ)       [in fluid, B = bulk modulus]
v = √(γP/ρ)      [in gas, γ = adiabatic index]
v = √(E/ρ)       [in solid, E = Young's modulus]
v_air ≈ 331.5 + 0.61T m/s  [T in Celsius]
v_air (0°C) = 331.5 m/s
```

### Intensity & Decibel Scale

```
I_ref = 10⁻¹² W/m²  [threshold of hearing]
β = 10·log(I/I_ref)  [decibel level, dB]
ΔI → +10 dB means I increases 10×
Δβ = 10·log(I₂/I₁)
```

### Doppler Effect

```
f_observed = f_source · [(v ± v_observer)/(v ∓ v_source)]

Convention:
+ for observer moving toward source
- for observer moving away from source
- for source moving toward observer
+ for source moving away from observer

f' = f(v + v_o)/(v - v_s)    [source toward obs, obs toward source]
f' = f(v - v_o)/(v + v_s)    [source away, obs away]
```

### Beats

```
f_beat = |f₁ - f₂|
y_total = 2A·cos(2π(f₁-f₂)t/2)·sin(2π(f₁+f₂)t/2)
Beat period: T_beat = 1/f_beat
```

### Shock Waves & Mach Number

```
Mach number: M = v_source/v_sound
Mach cone half-angle: sinθ = v/v_s = 1/M
Sonic boom when M > 1
```

---

# 7. Thermodynamics & Kinetic Theory

## 7.1 Kinetic Theory of Gases

### Basic Relations

```
PV = nRT = NkT
P = (1/3)ρ<v²> = (2/3)(N/V)(½m<v²>)
Average KE per molecule: ½m<v²> = (3/2)kT
Total internal energy: U = (f/2)nRT  [f = degrees of freedom]
```

### Speed Distribution

```
RMS speed:     v_rms = √(3RT/M) = √(3kT/m)
Mean speed:    v_mean = √(8RT/πM) = √(8kT/πm)
Most probable: v_p = √(2RT/M) = √(2kT/m)
v_p : v_mean : v_rms = 1 : 1.128 : 1.225 = √2 : √(8/π) : √3
Maxwell speed distribution:
  f(v) = 4π(m/2πkT)^(3/2)·v²·e^(-mv²/2kT)
```

### Degrees of Freedom & Equipartition

```
Monatomic: f = 3  [3 translational]
Diatomic (rigid): f = 5  [3 trans + 2 rot]
Diatomic (non-rigid): f = 7  [+ 2 vibrational]
Polyatomic linear: f = 5 or 7
Polyatomic non-linear: f = 6

Equipartition theorem: Average energy per degree = ½kT
C_V = (f/2)R
C_P = C_V + R = (f/2+1)R
γ = C_P/C_V = 1 + 2/f
Monatomic: γ = 5/3
Diatomic: γ = 7/5
Polyatomic: γ = 4/3
```

### Mean Free Path

```
λ = 1/(√2·π·d²·n)    [n = number density]
λ = kT/(√2·π·d²·P)
Collision frequency: Z = √2·π·d²·n·v_mean
Relaxation time: τ = λ/v_rms
```

## 7.2 Laws of Thermodynamics

### Zeroth Law
If A is in thermal equilibrium with B, and B with C, then A is in equilibrium with C.

### First Law

```
dU = δQ - δW
ΔU = Q - W
For ideal gas: ΔU = nC_VΔT
W = ∫P dV
```

### Thermodynamic Processes

```
Isothermal (T = const): PV = const, ΔU = 0, Q = W = nRT·ln(V₂/V₁)
Adiabatic (Q = 0):      PV^γ = const, TV^(γ-1) = const, TP^(-γ/(γ-1)) = const
                        W = (P₁V₁ - P₂V₂)/(γ-1) = nC_V(T₁-T₂)
Isochoric (V = const):  W = 0, ΔU = Q = nC_VΔT
Isobaric (P = const):   W = PΔV = nRΔT, Q = nC_PΔT, ΔU = nC_VΔT
Polytropic:             PV^n = const
                        W = (P₁V₁-P₂V₂)/(n-1) for n≠1
```

### Work in Different Processes

```
Isothermal: W = nRT·ln(V₂/V₁) = nRT·ln(P₁/P₂)
Adiabatic:  W = (P₁V₁-P₂V₂)/(γ-1)
Isochoric:  W = 0
Isobaric:   W = nRΔT = PΔV
```

### Second Law

```
Entropy: dS = δQ_rev/T
ΔS = ∫dQ_rev/T
For irreversible process: dS > δQ/T
Universe: ΔS_universe ≥ 0
Entropy of ideal gas: ΔS = nC_V·ln(T₂/T₁) + nR·ln(V₂/V₁)
                     ΔS = nC_P·ln(T₂/T₁) - nR·ln(P₂/P₁)
```

## 7.3 Heat Engines & Refrigerators

### Carnot Engine

```
Efficiency: η = 1 - T_cold/T_hot = W_net/Q_hot
η_Carnot = (T_H - T_C)/T_H   [maximum possible efficiency]
COP_refrigerator = T_C/(T_H - T_C) = Q_C/W
COP_heat pump = T_H/(T_H - T_C) = Q_H/W
COP_ref × (T_H-T_C)/T_C = 1 - η_Carnot... = 1 is wrong
COP_ref = Q_C/W,   COP_hp = Q_H/W = 1 + COP_ref
```

### Carnot Cycle Processes

```
1→2: Isothermal expansion at T_H (absorbs Q_H)
2→3: Adiabatic expansion
3→4: Isothermal compression at T_C (rejects Q_C)
4→1: Adiabatic compression
W_net = Q_H - Q_C
η = W_net/Q_H = 1 - Q_C/Q_H = 1 - T_C/T_H
```

## 7.4 Heat Transfer

### Conduction

```
Q/t = -kA(dT/dx) = kA(T₁-T₂)/L   [Fourier's Law]
R_thermal = L/(kA)
R in series: R_total = ΣRᵢ
R in parallel: 1/R_total = Σ1/Rᵢ
Heat current I_Q = ΔT/R_thermal
```

### Convection

```
Q = hA(T_surface - T_fluid)   [Newton's law of cooling]
h = convective heat transfer coefficient
```

### Radiation

```
Power radiated: P = εσAT⁴         [Stefan-Boltzmann Law]
σ = 5.67×10⁻⁸ W/m²K⁴
Net power: P_net = εσA(T⁴-T_surr⁴)
Wien's Displacement Law: λ_max·T = b = 2.898×10⁻³ m·K
For blackbody: ε = 1
Newton's Law of Cooling: dT/dt = -k(T-T_ambient)
T(t) = T_ambient + (T₀-T_ambient)e^(-kt)
```

---

# 8. Electrostatics

## 8.1 Coulomb's Law

```
F = kq₁q₂/r² = q₁q₂/(4πε₀r²)
k = 8.99×10⁹ N·m²/C²
ε₀ = 8.85×10⁻¹² C²/(N·m²)
In medium: F = q₁q₂/(4πε₀εᵣr²)
εᵣ = relative permittivity (dielectric constant)
```

## 8.2 Electric Field

### Point Charge

```
E�� = kq/r² r̂ = q/(4πε₀r²) r̂
E = kq/r²         [magnitude]
Superposition: E⃗_total = ΣE⃗ᵢ
```

### Continuous Distributions

```
dE⃗ = k·dq/r² r̂
Line charge (λ C/m, infinite): E = λ/(2πε₀r)    [perpendicular]
Sheet charge (σ C/m², infinite): E = σ/(2ε₀)     [uniform field]
Ring (radius R, on axis at x): E_x = kQx/(R²+x²)^(3/2)
Disc (radius R, on axis at x): E = σ/(2ε₀)[1 - x/√(x²+R²)]
Inside hollow sphere: E = 0
Outside hollow sphere: E = kQ/r²
Inside solid sphere (r<R): E = kQr/R³ = ρr/(3ε₀)
Outside solid sphere: E = kQ/r²
```

### Electric Dipole

```
Dipole moment: p⃗ = qd (from -q to +q)
E on axial line: E = 2kp/r³    [for r>>d]
E on equatorial line: E = kp/r³ [for r>>d, opposite direction to p⃗]
General: E = kp/r³·√(1+3cos²θ)
Torque on dipole in E⃗: τ⃗ = p⃗ × E⃗, |τ| = pE·sinθ
PE of dipole: U = -p⃗·E⃗ = -pE·cosθ
Force on dipole in non-uniform E⃗: F = p·dE/dx (along field)
```

## 8.3 Gauss's Law

```
∮E⃗·dA⃗ = Q_enc/ε₀
Applications:
  Infinite wire: E = λ/(2πε₀r)
  Infinite plane: E = σ/(2ε₀)
  Sphere: E = Q/(4πε₀r²) for r>R; E=0 inside conductor
  Conductor: E_surface = σ/ε₀ (just outside)
```

## 8.4 Electric Potential

### Point Charge

```
V = kq/r = q/(4πε₀r)
Superposition: V = ΣkqᵢI/rᵢ
W = q(V_A - V_B)        [work done by electric force]
E�� = -∇V = -(∂V/∂x î + ∂V/∂y ĵ + ∂V/∂z k̂)
E_x = -dV/dx  (in 1D)
```

### Potential of Distributions

```
Dipole: V = kp·cosθ/r² = kp⃗·r̂/r²
Sphere (outside): V = kQ/r
Sphere (inside conductor): V = kQ/R = constant
Sphere (inside, solid uniformly charged): V = kQ(3R²-r²)/(2R³)
V at center of sphere = 3/2 × V at surface
```

### Equipotential Surfaces

```
E�� is perpendicular to equipotential surfaces
No work done moving charge along equipotential
Conductor surface is an equipotential
```

## 8.5 Capacitors

### Capacitance

```
C = Q/V
Parallel plate: C = ε₀A/d
With dielectric: C = Kε₀A/d  (K = dielectric constant)
Spherical: C = 4πε₀R  (isolated sphere)
Cylindrical: C = 2πε₀L/ln(b/a)
```

### Energy in Capacitor

```
U = Q²/2C = ½CV² = QV/2
Energy density: u = ½ε₀E² (in vacuum)
u = ½Kε₀E²        (with dielectric)
```

### Capacitor Combinations

```
Series: 1/C_eq = Σ1/Cᵢ    (same charge, different voltage)
Parallel: C_eq = ΣCᵢ       (same voltage, different charge)
```

### Dielectrics

```
E_inside = E₀/K = E₀/εᵣ
P⃗ = χ_e·ε₀·E⃗            [polarization]
D⃗ = ε₀E⃗ + P⃗ = ε₀εᵣE⃗ = εE⃗
∮D⃗·dA⃗ = Q_free_enc
Bound charge density: σ_b = P⃗·n̂   [surface]
Bound volume charge: ρ_b = -∇·P⃗
```

## 8.6 Van de Graaff Generator & Corona Discharge

```
Maximum voltage: V_max = R·E_breakdown
For air: E_breakdown ≈ 3×10⁶ V/m
V_max(air) ≈ 3×10⁶ × R (Volts, R in meters)
```

---

# 9. Current Electricity

## 9.1 Basic Concepts

```
Current: I = dq/dt = nAvq_e
Current density: J⃗ = nqv⃗_d = σE⃗
Ohm's Law: V = IR, J⃗ = σE⃗, E⃗ = ρJ⃗
Resistivity: ρ = 1/σ = E/J
Resistance: R = ρL/A
Temperature dependence: ρ = ρ₀(1 + αT)
For metals: α > 0 (resistance increases with T)
For semiconductors: α < 0
Drift velocity: v_d = eEτ/m = J/ne
Mobility: μ = v_d/E = eτ/m
σ = neμ = ne²τ/m
```

### Power & Energy

```
P = IV = I²R = V²/R
Energy: E = Pt = IVt = I²Rt = V²t/R
EMF: ε = dW/dq
Terminal voltage: V = ε - Ir    [battery with internal resistance r]
Maximum power transfer: R_load = r_internal
Max power = ε²/4r
```

## 9.2 Circuit Analysis

### Kirchhoff's Laws

```
KCL: ΣI_in = ΣI_out  [at any node, charge conservation]
KVL: ΣV = 0          [around any closed loop, energy conservation]
```

### Resistor Combinations

```
Series: R_eq = ΣRᵢ        [same current]
Parallel: 1/R_eq = Σ1/Rᵢ  [same voltage]
Two in parallel: R = R₁R₂/(R₁+R₂)
Current divider: I₁ = I·R₂/(R₁+R₂)
Voltage divider: V₁ = V·R₁/(R₁+R₂)
```

### Wheatstone Bridge

```
Balanced: P/Q = R/S  or  PS = QR
Galvanometer reads zero when balanced
Sensitivity maximum when all arms equal
```

### RC Circuits

```
Charging: q(t) = CV(1-e^(-t/RC)), I = (V/R)e^(-t/RC)
Discharging: q(t) = q₀e^(-t/RC), I = I₀e^(-t/RC)
Time constant: τ = RC
At t=τ: charge = 63.2% of max (charging) or 36.8% of max (discharging)
V_C = V₀(1-e^(-t/τ)) [charging from 0]
V_C = V₀e^(-t/τ)    [discharging]
```

### Meter Bridge / Potentiometer

```
Unknown resistance: X = R·l₂/l₁    [meter bridge, balance condition]
EMF comparison: ε₁/ε₂ = l₁/l₂      [potentiometer]
Internal resistance: r = R(l₁-l₂)/l₂ [potentiometer method]
```

---

# 10. Magnetism & Magnetic Effects of Current

## 10.1 Magnetic Force

### On Moving Charge

```
F⃗ = qv⃗ × B⃗
|F| = qvB·sinθ
F on electron: F⃗ = -e(v⃗ × B⃗)
Cyclotron motion: r = mv/(qB), T = 2πm/(qB), f = qB/(2πm)
Pitch of helix: p = v_∥ × T = 2πmv_∥/(qB)
```

### On Current-Carrying Conductor

```
dF⃗ = I(dL⃗ × B⃗)
F⃗ = IL⃗ × B⃗     [straight wire, uniform B]
|F| = BIL·sinθ
```

### Force Between Parallel Wires

```
F/L = μ₀I₁I₂/(2πd)
Parallel currents: attractive force
Anti-parallel: repulsive force
μ₀ = 4π×10⁻⁷ T·m/A
```

## 10.2 Biot-Savart Law

```
dB⃗ = (μ₀/4π)·(I dL⃗ × r̂)/r²
B = (μ₀/4π)·∫(I dL × r̂)/r²
```

### Magnetic Field Formulas

```
Infinite straight wire: B = μ₀I/(2πr)    [at distance r]
Semi-infinite wire (at end): B = μ₀I/(4πr)
Finite wire (at perpendicular distance r): B = μ₀I/(4πr)(sinα₁+sinα₂)
Circular loop (center): B = μ₀I/(2R)
Circular arc (center): B = μ₀Iθ/(4πR)   [θ = angle subtended]
Circular loop (on axis, at distance x): B = μ₀IR²/(2(R²+x²)^(3/2))
Solenoid (inside, infinite): B = μ₀nI    [n = turns per unit length]
Solenoid (at end): B = μ₀nI/2
Toroid (inside): B = μ₀NI/(2πr)         [r = radius at that point]
Toroid (outside): B = 0
```

## 10.3 Ampere's Law

```
∮B⃗·dl⃗ = μ₀I_enclosed
Applications:
  Long straight wire: B = μ₀I/(2πr)
  Solenoid: B = μ₀nI (inside), B ≈ 0 (outside)
  Toroid: B = μ₀NI/(2πr) (inside), B = 0 (outside)
Inside conductor (radius r < R): B = μ₀Ir/(2πR²)
```

## 10.4 Magnetic Dipole & Materials

### Magnetic Dipole

```
Magnetic moment: m⃗ = IA·n̂  [current loop, A = area]
m = NIA   [N-turn coil]
Torque: τ⃗ = m⃗ × B⃗, |τ| = mB·sinθ
PE: U = -m⃗·B⃗ = -mB·cosθ
On axial line: B = μ₀·2m/(4πr³)
On equatorial line: B = μ₀m/(4πr³)
Bar magnet: M = m/Volume
```

### Magnetic Materials

```
B⃗ = μ₀(H⃗ + M⃗) = μ₀μᵣH⃗ = μH⃗
Susceptibility: χ_m = M/H, so μᵣ = 1 + χ_m
Diamagnetic: χ_m < 0 (slightly), μᵣ < 1 (slightly), repelled
Paramagnetic: χ_m > 0 (slightly), μᵣ > 1 (slightly), attracted weakly
Ferromagnetic: χ_m >> 0, μᵣ >> 1, strongly attracted
Curie's Law (paramagnetic): M = C·B/T
Curie-Weiss (ferromagnetic): χ = C/(T-T_C)   [T > T_Curie]
```

## 10.5 Hall Effect

```
Hall voltage: V_H = IB/(ned) = BI/(nqd)
Hall coefficient: R_H = 1/(ne)    [for electrons]
R_H = 1/(pe)                      [for holes]
Hall field: E_H = v_d·B = J·B/(ne) = R_H·J·B
n = IB/(e·V_H·d)   [carrier concentration from Hall]
```

---

# 11. Electromagnetic Induction

## 11.1 Faraday's Law

```
ε = -dΦ_B/dt      [Faraday's Law]
Φ_B = ∫B⃗·dA⃗ = BA·cosθ  [for uniform B]
ε = -N·dΦ/dt      [N-turn coil]
Flux linkage: NΦ = LI  [for inductor]
```

## 11.2 Inductance

### Self-Inductance

```
ε = -L·dI/dt
L = NΦ/I = μ₀N²A/l   [solenoid]
L = μ₀N²A/l = μ₀n²V  [solenoid, n = turns/length]
L = (μ₀/2π)·ln(b/a)·l [coaxial cable, per unit length]
Energy: U = ½LI²
Energy density: u = B²/(2μ₀)
```

### Mutual Inductance

```
M = N₂Φ₂₁/I₁ = N₁Φ₁₂/I₂
ε₂ = -M·dI₁/dt
ε₁ = -M·dI₂/dt
M = k√(L₁L₂)   [k = coupling coefficient, 0≤k≤1]
For coaxial solenoids: M = μ₀N₁N₂A/l
```

## 11.3 Motional EMF

```
ε = BLv           [rod of length L moving at v in field B]
ε = ∫(v⃗ × B⃗)·dL⃗ [general]
Power: P = B²L²v²/R = ε²/R
Force on rod: F = BIL = B²L²v/R (opposing motion)
ε = ½BωL²        [rotating rod, one end at center]
```

## 11.4 LR Circuits

```
Growth: I = (ε/R)(1 - e^(-Rt/L)) = I₀(1-e^(-t/τ))
Decay: I = I₀·e^(-Rt/L) = I₀·e^(-t/τ)
Time constant: τ = L/R
Energy stored: U = ½LI²
Energy dissipated during decay: U = ½LI₀²
```

## 11.5 LC & LCR Circuits

### LC Oscillations

```
q(t) = q₀·cos(ωt)     [LC oscillation, undamped]
ω = 1/√(LC)
I = -q₀ω·sin(ωt) = I₀·sin(ωt+π/2)
Energy: U_total = q₀²/2C = ½LI₀² = constant
U_E = q²/2C,  U_B = ½LI²
```

### LCR Damped Oscillations

```
d²q/dt² + (R/L)dq/dt + q/(LC) = 0
q(t) = q₀e^(-Rt/2L)·cos(ω't)
ω' = √(1/LC - R²/4L²) = √(ω₀² - β²)
β = R/2L
Overdamped: R² > 4L/C
Critical: R² = 4L/C
Underdamped: R² < 4L/C
```

---

# 12. Alternating Current

## 12.1 AC Basics

```
V(t) = V₀sin(ωt) = V₀sin(2πft)
I(t) = I₀sin(ωt - φ)
V_rms = V₀/√2
I_rms = I₀/√2
Average power: P = V_rms·I_rms·cosφ = ½V₀I₀cosφ
Power factor: cosφ = R/Z
```

## 12.2 Impedance

### Individual Elements

```
Resistor:   Z_R = R, φ = 0,  V and I in phase
Inductor:   Z_L = jωL = jX_L,  X_L = ωL,  φ = +π/2  (V leads I)
Capacitor:  Z_C = 1/(jωC) = -jX_C, X_C = 1/(ωC), φ = -π/2 (I leads V)
```

### Series LCR

```
Z = √(R² + (X_L - X_C)²) = √(R² + (ωL - 1/ωC)²)
tanφ = (X_L - X_C)/R
I₀ = V₀/Z
Resonance: X_L = X_C  →  ω₀ = 1/√(LC), Z = R (minimum), I = maximum
Q-factor = ω₀L/R = 1/(ω₀CR) = (1/R)√(L/C)
Bandwidth: Δω = R/L = ω₀/Q
Half-power frequencies: ω = ω₀ ± R/2L
```

### Parallel LCR

```
Admittance: Y = 1/Z = G + jB
Y_R = 1/R = G
Y_L = 1/(jωL) = -j/(ωL)
Y_C = jωC
Parallel resonance: ω₀ = 1/√(LC) [ideal: same as series]
At resonance in parallel: I_source is minimum, Z is maximum
Z_resonance = L/(RC)
```

## 12.3 Transformers

```
V_s/V_p = N_s/N_p = turns ratio k
I_s/I_p = N_p/N_s = 1/k
V_p·I_p = V_s·I_s   [ideal: 100% efficiency]
Efficiency: η = P_s/P_p = V_s·I_s/(V_p·I_p)
Step-up: N_s > N_p,  V_s > V_p,  I_s < I_p
Step-down: N_s < N_p,  V_s < V_p,  I_s > I_p
Losses: eddy current (iron core), hysteresis, copper loss (I²R)
To reduce eddy currents: laminated core
```

---

# 13. Electromagnetic Waves

## 13.1 Maxwell's Equations

```
∮E⃗·dA⃗ = Q_enc/ε₀                    [Gauss's law E]
∮B⃗·dA⃗ = 0                            [Gauss's law B, no monopoles]
∮E⃗·dl⃗ = -dΦ_B/dt                    [Faraday's law]
∮B⃗·dl⃗ = μ₀(I + ε₀dΦ_E/dt)          [Ampere-Maxwell law]

Displacement current: I_D = ε₀·dΦ_E/dt = ε₀·d(∮E⃗·dA⃗)/dt
```

### EM Wave Equations

```
∇²E⃗ = μ₀ε₀·∂²E⃗/∂t²
∇²B⃗ = μ₀ε₀·∂²B⃗/∂t²
Speed: c = 1/√(μ₀ε₀) = 3×10⁸ m/s
In medium: v = 1/√(με) = c/√(μᵣεᵣ) = c/n
Refractive index: n = √(μᵣεᵣ) ≈ √εᵣ (for non-magnetic)
```

### Properties of EM Waves

```
E��, B⃗, and direction of propagation are mutually perpendicular
E��/B₀ = c
Intensity: I = ½ε₀cE₀² = cε₀E_rms² = E₀B₀/(2μ₀) = S_avg
Poynting vector: S⃗ = E⃗ × B⃗/μ₀   [energy flux]
Radiation pressure: P = I/c (absorbed), P = 2I/c (reflected)
Momentum: p = U/c  [absorbed]
```

### EM Spectrum (Wavelength ranges)

```
Radio waves:       λ > 1 mm  (f < 10¹² Hz)
Microwaves:        1 mm - 1 m
Infrared:          700 nm - 1 mm
Visible:           400 nm - 700 nm
Ultraviolet:       10 nm - 400 nm
X-rays:            0.01 nm - 10 nm
Gamma rays:        λ < 0.01 nm
```

---

# 14. Ray Optics & Optical Instruments

## 14.1 Reflection

### Laws of Reflection

```
Angle of incidence = Angle of reflection
Incident ray, reflected ray, normal are coplanar
```

### Spherical Mirrors

```
Mirror formula: 1/v + 1/u = 1/f = 2/R
Magnification: m = -v/u = h'/h
Sign convention: distances measured from pole
  - Real object: u negative
  - Real image: v negative (same side as object)
  - Virtual image: v positive (behind mirror)
f = R/2   [focal length = half radius]
Concave: f < 0 (reflecting side is concave)
Convex: f > 0 (reflecting side is convex)
Power of mirror: P = 1/f (in meters), unit = Diopter
```

### New Cartesian Sign Convention

```
All distances from the pole O
Distances in direction of incident light: positive
Distances opposite to incident light: negative
Heights above principal axis: positive
Heights below principal axis: negative
```

## 14.2 Refraction

### Snell's Law

```
n₁sinθ₁ = n₂sinθ₂
n = c/v = speed in vacuum / speed in medium
n = √(μᵣεᵣ) for EM waves
```

### Critical Angle & Total Internal Reflection

```
sinθ_c = n₂/n₁ = 1/n₁₂   [for n₁ > n₂]
TIR occurs when θ > θ_c and light goes from denser to rarer
θ_c (glass-air) ≈ 42°
Optical fiber: n_core > n_cladding
Acceptance angle: sinθ_a = √(n₁²-n₂²) = NA  [numerical aperture]
```

### Refraction at Spherical Surface

```
n₁/u + n₂/v = (n₂-n₁)/R
m = n₁v/(n₂u)
```

### Thin Lens Formula

```
1/v - 1/u = 1/f
Lens maker's equation: 1/f = (n-1)[1/R₁ - 1/R₂]
Magnification: m = v/u = f/(f+u) = (f-v)/f
Power: P = 1/f (f in meters)
For combination: P = P₁ + P₂ + P₃ + ...
1/f = 1/f₁ + 1/f₂ - d/(f₁f₂)  [separated by d]
```

### Lenses

```
Convex lens: f > 0
Concave lens: f < 0
Converging: P > 0
Diverging: P < 0
1 Diopter = 1 m⁻¹
```

## 14.3 Prism

```
At minimum deviation: r₁ = r₂ = A/2, i₁ = i₂ = (A+δ_m)/2
n = sin((A+δ_m)/2) / sin(A/2)
For small angle prism: δ = (n-1)A
Deviation: δ = (i₁+i₂) - A = i+e-A
Angle of prism: A = r₁+r₂
Conditions: r₁, r₂ must be < θ_c for TIR not to occur
Dispersion: dδ/dλ = (dn/dλ)A  [angular dispersion]
Dispersive power: ω = (n_V-n_R)/(n_Y-1) = (δ_V-δ_R)/δ_Y
```

## 14.4 Optical Instruments

### Simple Microscope (Magnifying Glass)

```
m = 1 + D/f  [image at near point D]
m = D/f      [image at infinity, relaxed eye]
D = 25 cm (least distance of distinct vision)
```

### Compound Microscope

```
m = m_o × m_e = (L/f_o)(1 + D/f_e)   [image at near point]
m = -L/f_o × D/f_e                    [image at infinity]
L = tube length (distance between lenses minus focal lengths)
Total length: L_tube = f_o + f_e + L
Resolution: d_min = 0.61λ/NA = 1.22λ/(2n·sinθ)
```

### Astronomical Telescope

```
m = -f_o/f_e   [image at infinity, normal adjustment]
m = -f_o/f_e × (1 + f_e/D)   [image at near point]
L (tube length) = f_o + f_e
Angular resolution: θ_min = 1.22λ/D  [Rayleigh criterion]
```

### Human Eye

```
Far point: infinity (normal vision)
Near point: 25 cm (D)
Accommodation: ability to change focal length
Range of accommodation: near point to far point
For myopia (short-sighted): concave lens, P = 1/f_corrective
For hypermetropia (long-sighted): convex lens
For presbyopia: bifocal lens
For astigmatism: cylindrical lens
```

---

# 15. Wave Optics

## 15.1 Young's Double Slit Experiment (YDSE)

```
Path difference: Δ = dsinθ ≈ dy/D  [d = slit sep, D = screen dist, y = position]
Bright fringes: Δ = nλ,  y_n = nλD/d
Dark fringes: Δ = (2n-1)λ/2,  y_n = (2n-1)λD/2d
Fringe width: β = λD/d
Central fringe: always bright
Intensity: I = 4I₀cos²(Δφ/2)
Phase difference: Δφ = 2π·Δ/λ = 2π·dy/(λD)
Max intensity (constructive): I_max = 4I₀
Min intensity (destructive): I_min = 0  [for equal sources]
I = I₁ + I₂ + 2√(I₁I₂)cos(Δφ)
```

### With Unequal Sources

```
I_max = (√I₁ + √I₂)²
I_min = (√I₁ - √I₂)²
Visibility: V = (I_max-I_min)/(I_max+I_min) = 2√(I₁I₂)/(I₁+I₂)
```

### With Oblique Source (YDSE Variations)

```
When source S is shifted up by y_0: central bright shifts down
Shift = y₀ × D/d (for source at distance d_s from slits)
When medium of RI n is between slits and screen: β_new = β/n
Extra path due to slab of thickness t, RI n: Δ = (n-1)t
Shift of fringe due to slab: y = (n-1)t × D/d
```

## 15.2 Interference

### Thin Film Interference

```
Path difference: 2nt·cosθ_r  [t = thickness, n = RI, θ_r = angle of refraction]
For nearly normal incidence (θ≈0): Δ = 2nt
Constructive (for phase change of π at both surfaces): Δ = mλ
Destructive: Δ = (m+½)λ
Phase change of π: reflection at denser medium
Colors appear when 2nt ≈ λ_visible
```

### Newton's Rings

```
Bright rings: r_n = √((2n-1)λR/2) = √((n-½)λR)
Dark rings: r_n = √(nλR)
Radius of nth dark ring: r_n = √(nλR)
Diameter: D_n = 2√(nλR)
D_n² = 4nλR
λ = (D_{n+m}² - D_n²)/(4mR)   [to find λ experimentally]
Center: always dark (destructive, phase change at lower surface)
```

## 15.3 Diffraction

### Single Slit Diffraction

```
Central maximum: width = 2λD/a  [a = slit width]
Minima: asinθ = mλ  (m = ±1, ±2, ...)
Secondary maxima: asinθ = (2m+1)λ/2
Intensity: I = I₀(sinα/α)²  where α = πasinθ/λ
Half-width of central max: sinθ = λ/a
Width of central max = 2λ/a (angular), 2λD/a (linear)
```

### Rayleigh Criterion (Resolution)

```
Circular aperture: θ_min = 1.22λ/D
Single slit: θ_min = λ/a
Resolving power of telescope: RP = D/(1.22λ)
Resolving power of microscope: RP = 2n·sinθ/λ = 2NA/λ
```

### Diffraction Grating

```
Grating equation: d·sinθ = mλ  [d = grating spacing]
d = 1/N  [N = number of lines per unit length]
Maximum order: m_max = d/λ  (since sinθ ≤ 1)
Resolving power: R = λ/dλ = mN  [N = total slits]
```

### X-Ray Diffraction (Bragg's Law)

```
2d·sinθ = nλ     [Bragg's Law]
d = spacing between crystal planes
θ = glancing angle
n = order of diffraction
```

## 15.4 Polarization

```
Malus's Law: I = I₀cos²θ   [θ = angle between polarizer and analyzer]
Brewster's angle: tanθ_B = n₂/n₁ = n  (for air to medium of RI n)
At Brewster's angle: reflected light is completely polarized (perpendicular)
θ_B + θ_r = 90°  [Brewster's angle + refracted angle = 90°]
Degree of polarization: P = (I_max - I_min)/(I_max + I_min)
```

---

# 16. Modern Physics & Photoelectric Effect

## 16.1 Photoelectric Effect

```
Einstein's equation: KE_max = hf - φ = hf - hf₀
φ = work function = hf₀  [h = Planck's constant]
f₀ = threshold frequency = φ/h
λ₀ = threshold wavelength = hc/φ
Stopping potential: eV₀ = KE_max = hf - φ
V₀ = h(f-f₀)/e = hc/e(1/λ - 1/λ₀)
KE_max depends on frequency, NOT intensity
Number of electrons ∝ intensity
```

### Planck's Constant

```
h = 6.626×10⁻³⁴ J·s
ℏ = h/2π = 1.055×10⁻³⁴ J·s
hc = 1240 eV·nm = 12400 eV·Å
```

## 16.2 de Broglie Waves

```
de Broglie wavelength: λ = h/p = h/(mv)
For electrons accelerated through V: λ = h/√(2meV) = 1.226/√V nm (V in volts)
λ = h/√(2mKE)
For photon: λ = h/p = hc/E
Uncertainty principle (Heisenberg):
  Δx·Δp_x ≥ ℏ/2
  ΔE·Δt ≥ ℏ/2
  ΔL·Δθ ≥ ℏ/2
```

## 16.3 Photons

```
Energy: E = hf = hc/λ
Momentum: p = h/λ = E/c
Mass equivalent: m_photon = E/c² = hf/c² = h/(λc)
Compton effect: Δλ = (h/m_e·c)(1-cosθ)
Compton wavelength: λ_C = h/(m_e·c) = 2.426×10⁻¹² m
Δλ_max = 2λ_C   [at θ = 180°]
```

---

# 17. Atomic Structure & Bohr Model

## 17.1 Rutherford Model

```
Distance of closest approach: d = kZe²/KE = 2kZe²/(mv²)
Impact parameter: b = (kZe²/4KE)cotθ
Scattering angle: cotθ = bKE/(kZe²/2) = 2b·KE/(kZe²)
Rutherford formula: dσ/dΩ = (Z₁Z₂e²/4KE)²·(1/sin⁴(θ/2))
```

## 17.2 Bohr Model of Hydrogen

```
Quantization: mvr = nℏ  [angular momentum]
Radius: r_n = n²a₀ = n²×0.529 Å  [Bohr radius a₀ = 0.529 Å]
Velocity: v_n = v₁/n = (e²/4πε₀ℏ)/n = αc/n  [α = fine structure constant]
Energy: E_n = -13.6/n² eV = -m_e(e²)²/(8ε₀²h²n²)
E_1 = -13.6 eV (ground state of H)
E_n = E_1/n²
Ionization energy = 13.6 eV
For hydrogen-like atom (atomic number Z):
  r_n = n²a₀/Z
  E_n = -13.6Z²/n² eV
  v_n = Zv₁/n
```

### Spectral Lines

```
Wave number: 1/λ = RH·Z²(1/n₁² - 1/n₂²)  [n₂ > n₁]
Rydberg constant: RH = 1.097×10⁷ m⁻¹
Series:
  Lyman: n₁=1, n₂=2,3... [UV region]
  Balmer: n₁=2, n₂=3,4... [visible]
  Paschen: n₁=3, n₂=4,5... [IR]
  Brackett: n₁=4, [IR]
  Pfund: n₁=5, [far IR]

First Lyman line: n=2→1: 1/λ = RH(1 - 1/4) = 3RH/4, λ = 121.6 nm
Series limit: 1/λ = RH/n₁²  [n₂→∞]
```

## 17.3 X-Rays

```
Moseley's Law: √f = a(Z-b)   [for K_α line, b ≈ 1]
Minimum wavelength: λ_min = hc/(eV) = 12400/V Å  (V in volts)
Characteristic X-rays: K_α, K_β, L_α etc.
K_α: n=2→1 transition, E_Kα = E_K - E_L
```

---

# 18. Nuclear Physics

## 18.1 Nuclear Properties

```
Nuclear radius: R = R₀A^(1/3), R₀ = 1.2 fm = 1.2×10⁻¹⁵ m
Nuclear density: ρ ≈ 2.3×10¹⁷ kg/m³ = constant for all nuclei
Mass number: A = Z + N  [protons + neutrons]
Nuclear mass: M_nucleus = Z·m_p + N·m_n - Δm (binding energy mass defect)
```

### Binding Energy

```
Mass defect: Δm = Z·m_H + N·m_n - M_atom   [using atomic masses]
Binding energy: BE = Δm·c²
BE per nucleon: BE/A = Δm·c²/A
1 amu = 931.5 MeV/c²
Max BE/A ≈ 8.8 MeV/nucleon [around A = 56, Iron]
BE/A for He = 7.07 MeV, for Fe = 8.79 MeV, for U = 7.6 MeV
Fission: heavy nucleus splits (BE/A increases)
Fusion: light nuclei merge (BE/A increases)
```

## 18.2 Radioactive Decay

### Decay Law

```
N(t) = N₀e^(-λt)
Activity: A = -dN/dt = λN = λN₀e^(-λt) = A₀e^(-λt)
Half-life: T₁/₂ = ln2/λ = 0.693/λ
Mean life: τ = 1/λ = T₁/₂/ln2 = 1.443T₁/₂
N(t) = N₀(1/2)^(t/T₁/₂)
Activity unit: 1 Becquerel (Bq) = 1 decay/s
1 Curie (Ci) = 3.7×10¹⁰ Bq
```

### Types of Decay

```
Alpha decay: ᴬ_Z X → ᴬ⁻⁴_{Z-2} Y + ⁴_₂He (α)
Beta-minus: ᴬ_Z X → ᴬ_{Z+1} Y + e⁻ + ν̄_e
Beta-plus: ᴬ_Z X → ᴬ_{Z-1} Y + e⁺ + ν_e
Gamma: excited nucleus → ground state + γ photon
Electron capture: ᴬ_Z X + e⁻ → ᴬ_{Z-1} Y + ν_e
```

### Q-Value

```
Q = (M_initial - M_final)c²   [in mass units]
Q = KE_products - KE_reactants
Q > 0: exothermic (spontaneous)
Q < 0: endothermic (needs energy)
```

## 18.3 Nuclear Reactions

```
Fission: ²³⁵U + n → ²³⁶U* → ⁹²Kr + ¹⁴¹Ba + 3n + ~200 MeV
Fusion: ²H + ³H → ⁴He + n + 17.6 MeV
Chain reaction: k = neutrons produced / neutrons absorbed
Critical mass: mass at which k = 1 (self-sustaining chain)
```

### Nuclear Force Properties

```
Short-range: acts within ~1-3 fm
Charge-independent: same for p-p, n-n, n-p
Strongly attractive at distances 0.5-3 fm
Repulsive at < 0.5 fm
Much stronger than electromagnetic at nuclear distances
```

---

# 19. Semiconductor Physics

## 19.1 Band Theory

```
Valence band: occupied by valence electrons
Conduction band: electrons free to move
Band gap E_g:
  Conductor: E_g = 0 or bands overlap
  Semiconductor: E_g ≈ 0.1-2 eV (Si: 1.1 eV, Ge: 0.67 eV, GaAs: 1.4 eV)
  Insulator: E_g > 5 eV
```

### Carrier Concentration

```
Intrinsic semiconductor: n = p = n_i
n_i = √(N_C·N_V)·e^(-E_g/2kT)
Mass action law: np = n_i²
n-type: n >> p, n ≈ N_D (donor concentration)
p-type: p >> n, p ≈ N_A (acceptor concentration)
```

### Current in Semiconductor

```
J = J_drift + J_diffusion
J_drift = e(nμ_n + pμ_p)E
J_diffusion = eD_n(dn/dx) - eD_p(dp/dx)
Einstein relation: D/μ = kT/e = V_T   [V_T = thermal voltage ≈ 26 mV at 300 K]
```

## 19.2 p-n Junction Diode

```
Built-in potential: V_0 = (kT/e)ln(N_A·N_D/n_i²)
Depletion width: W = √(2ε_s(V_0-V)(N_A+N_D)/(e·N_A·N_D))
Diode equation: I = I_s(e^(V/nV_T) - 1)   [ideal diode, n = ideality factor]
Forward bias: V > 0.3V (Ge), > 0.6V (Si)
Reverse saturation: I ≈ -I_s (very small)
Dynamic resistance: r_d = V_T/I = 26mV/I
```

### Rectifier

```
Half-wave: V_dc = V_m/π, ripple factor = 1.21
Full-wave: V_dc = 2V_m/π, ripple factor = 0.48
Bridge rectifier: same as full-wave
Ripple factor = V_rms_ac/V_dc
```

### Zener Diode

```
Operates in reverse breakdown
V_Z = zener voltage (constant)
I_Z = current through zener (variable)
Used as voltage regulator
Max power: P_Z = V_Z·I_Z_max
```

## 19.3 Transistors

### BJT (Bipolar Junction Transistor)

```
α = I_C/I_E  [common-base current gain, α < 1]
β = h_FE = I_C/I_B  [common-emitter current gain, β >> 1]
α = β/(β+1),  β = α/(1-α)
I_E = I_C + I_B
KVL: V_CE = V_CC - I_C·R_C
Voltage gain: A_V = -β·R_C/r_e   [common emitter]
r_e ≈ 26mV/I_E
```

### MOSFET

```
n-MOSFET: V_GS > V_th to turn on
Saturation: I_D = (k/2)(V_GS - V_th)²
Linear: I_D = k[(V_GS-V_th)V_DS - V_DS²/2]
k = μ_n·C_ox·W/L = process transconductance parameter × W/L
Transconductance: g_m = ∂I_D/∂V_GS = √(2k·I_D)
```

## 19.4 Logic Gates

```
NOT: Y = A'
AND: Y = A·B
OR: Y = A+B
NAND: Y = (AB)' = A' + B'  [De Morgan]
NOR: Y = (A+B)' = A'·B'   [De Morgan]
XOR: Y = A⊕B = A'B + AB'
XNOR: Y = (A⊕B)' = A'B' + AB
Half adder: Sum = A⊕B, Carry = AB
Full adder: Sum = A⊕B⊕C_in, Carry = AB + C_in(A⊕B)
```

---

# 20. Special Theory of Relativity

## 20.1 Postulates

1. Laws of physics are same in all inertial frames
2. Speed of light c is same in all inertial frames

## 20.2 Lorentz Transformations

```
x' = γ(x - vt)
y' = y
z' = z
t' = γ(t - vx/c²)

Inverse:
x = γ(x' + vt')
t = γ(t' + vx'/c²)

Lorentz factor: γ = 1/√(1-v²/c²) = 1/√(1-β²)
β = v/c
γ ≥ 1, γ = 1 when v = 0, γ→∞ as v→c
```

## 20.3 Relativistic Effects

### Time Dilation

```
Δt = γ·Δt₀   [Δt₀ = proper time in rest frame]
Δt > Δt₀ always (moving clock runs slow)
Twin paradox: traveling twin ages less
```

### Length Contraction

```
L = L₀/γ      [L₀ = proper length in rest frame]
L < L₀ (moving rod appears shorter in direction of motion)
Perpendicular lengths unchanged
```

### Velocity Addition

```
u' = (u - v)/(1 - uv/c²)   [relativistic velocity addition]
u = (u' + v)/(1 + u'v/c²)
If u = c: u' = c  [light speed invariant]
For non-relativistic: u' ≈ u - v
```

## 20.4 Relativistic Dynamics

```
Relativistic momentum: p = γmv = m₀v/√(1-v²/c²)
Relativistic KE: KE = (γ-1)m₀c²
Rest energy: E₀ = m₀c²
Total energy: E = γm₀c² = KE + m₀c²
Energy-momentum relation: E² = (pc)² + (m₀c²)²
For photon (m₀=0): E = pc = hf
Relativistic force: F⃗ = dp⃗/dt = d(γmv⃗)/dt
Four-momentum: p^μ = (E/c, p⃗)
```

## 20.5 Relativistic Doppler Effect

```
f_obs = f_source·√((1-β)/(1+β))  [source moving away]
f_obs = f_source·√((1+β)/(1-β))  [source approaching]
Redshift: z = (λ_obs - λ_emit)/λ_emit = √((1+β)/(1-β)) - 1
For v << c: f_obs ≈ f_source(1 ∓ v/c)
```

---

# 21. Astrophysics & Cosmology

## 21.1 Stellar Physics

```
Luminosity: L = 4πR²σT⁴  [Stefan-Boltzmann for star]
Apparent magnitude: m = -2.5log₁₀(F) + const
Absolute magnitude: M = m - 5log₁₀(d/10 pc)
Distance modulus: m - M = 5log₁₀(d/10 pc)
Parsec: 1 pc = 3.086×10¹⁶ m = 3.26 ly
Parallax: p = 1/d  [d in pc, p in arcsec]
Luminosity-Magnitude: M₁ - M₂ = -2.5log₁₀(L₁/L₂)
Sun: L☉ = 3.85×10²⁶ W, M☉ = 1.99×10³⁰ kg, R☉ = 6.96×10⁸ m
```

### Hertzsprung-Russell Diagram

```
Main sequence: core hydrogen burning
Red giant: expanded, cooler surface
White dwarf: electron degeneracy pressure supports
Neutron star: neutron degeneracy pressure
Black hole: gravitational collapse, R_s = 2GM/c²
```

## 21.2 Black Holes & Compact Objects

```
Schwarzschild radius: r_s = 2GM/c²
For Earth: r_s ≈ 9 mm
For Sun: r_s ≈ 3 km
Event horizon radius = r_s for non-rotating BH
Hawking temperature: T_H = ℏc³/(8πGMk_B)
Hawking radiation power: P = ℏc⁶/(15360πG²M²)
BH lifetime: t ≈ 5120πG²M³/(ℏc⁴)
```

## 21.3 Cosmology

```
Hubble's Law: v = H₀·d
H₀ ≈ 67-73 km/s/Mpc (current controversy)
Hubble time: t_H = 1/H₀ ≈ 14 Gyr
Age of universe: ≈ 13.8 Gyr
Friedmann equation: (ȧ/a)² = 8πGρ/3 - kc²/a²
Redshift: z = (λ_obs - λ_emit)/λ_emit
z + 1 = a₀/a  [scale factor]
CMB temperature: T_CMB = 2.725 K
```

---

# 22. Dimensional Analysis & Mathematical Tools

## 22.1 Dimensional Analysis

### Fundamental Dimensions (SI)

```
Length: [L] = m
Mass: [M] = kg
Time: [T] = s
Temperature: [θ] = K
Electric current: [A] = A (ampere)
Luminous intensity: [J] = cd
Amount of substance: [N] = mol
```

### Important Dimensional Formulas

```
Force: [MLT⁻²]
Energy: [ML²T⁻²]
Power: [ML²T⁻³]
Pressure: [ML⁻¹T⁻²]
Momentum: [MLT⁻¹]
Angular momentum: [ML²T⁻¹]
Planck's constant: [ML²T⁻¹]
Electric charge: [AT]
Electric field: [MLT⁻³A⁻¹]
Magnetic field: [MT⁻²A⁻¹]
Capacitance: [M⁻¹L⁻²T⁴A²]
Inductance: [ML²T⁻²A⁻²]
Resistance: [ML²T⁻³A⁻²]
Permittivity: [M⁻¹L⁻³T⁴A²]
Permeability: [MLT⁻²A⁻²]
Gravitational constant: [M⁻¹L³T⁻²]
Boltzmann constant: [ML²T⁻²θ⁻¹]
Gas constant: [ML²T⁻²θ⁻¹N⁻¹]
Stefan-Boltzmann constant: [MT⁻³θ⁻⁴]
Viscosity: [ML⁻¹T⁻¹]
Surface tension: [MT⁻²]
Thermal conductivity: [MLT⁻³θ⁻¹]
```

## 22.2 Mathematical Tools

### Vector Calculus

```
Gradient: ∇f = ∂f/∂x î + ∂f/∂y ĵ + ∂f/∂z k̂
Divergence: ∇·F⃗ = ∂Fx/∂x + ∂Fy/∂y + ∂Fz/∂z
Curl: ∇×F⃗ = |î  ĵ  k̂|
               |∂x ∂y ∂z|
               |Fx Fy Fz|
Laplacian: ∇²f = ∂²f/∂x² + ∂²f/∂y² + ∂²f/∂z²
Divergence theorem: ∮S F⃗·dA⃗ = ∫V ∇·F⃗ dV
Stokes' theorem: ∮C F⃗·dl⃗ = ∫S (∇×F⃗)·dA⃗
```

### Useful Integrals

```
∫x^n dx = x^(n+1)/(n+1) + C    [n ≠ -1]
∫1/x dx = ln|x| + C
∫e^ax dx = e^ax/a + C
∫sinx dx = -cosx + C
∫cosx dx = sinx + C
∫sin²x dx = x/2 - sin2x/4 + C
∫cos²x dx = x/2 + sin2x/4 + C
∫x·e^x dx = e^x(x-1) + C
∫ln(x) dx = x·ln(x) - x + C
∫0→∞ x^n·e^(-x) dx = n!  [Gamma function]
∫-∞→∞ e^(-x²) dx = √π
∫0→∞ e^(-ax²) dx = √(π/a)/2
```

### Series Expansions

```
e^x = 1 + x + x²/2! + x³/3! + ...
sinx = x - x³/3! + x⁵/5! - ...
cosx = 1 - x²/2! + x⁴/4! - ...
ln(1+x) = x - x²/2 + x³/3 - ...   [|x| < 1]
(1+x)^n = 1 + nx + n(n-1)x²/2! + ...  [|x| < 1]
(1+x)^(-1) ≈ 1-x      [|x| << 1]
(1+x)^(1/2) ≈ 1+x/2   [|x| << 1]
(1-x)^(-1/2) ≈ 1+x/2  [|x| << 1]
```

### Spherical Coordinates

```
x = r·sinθ·cosφ
y = r·sinθ·sinφ
z = r·cosθ
Volume element: dV = r²·sinθ·dr·dθ·dφ
Surface element: dA = r²·sinθ·dθ·dφ
∇²f = (1/r²)∂/∂r(r²∂f/∂r) + (1/r²sinθ)∂/∂θ(sinθ∂f/∂θ) + (1/r²sin²θ)∂²f/∂φ²
```

---

# 23. Advanced Mechanics (Lagrangian & Hamiltonian)

## 23.1 Lagrangian Mechanics

```
Lagrangian: L = T - V   [kinetic - potential energy]
Generalized coordinates: q_i
Generalized momenta: p_i = ∂L/∂q̇_i
Euler-Lagrange equations: d/dt(∂L/∂q̇_i) - ∂L/∂q_i = 0
For conservative forces: F_i = -∂V/∂q_i
```

### Examples

```
Particle in 1D: L = ½mẋ² - V(x)
  → mẍ = -dV/dx = F

Simple pendulum: L = ½mL²θ̇² - mgL(1-cosθ)
  → mL²θ̈ + mgLsinθ = 0
  → θ̈ + (g/L)sinθ = 0

Spring-mass: L = ½mẋ² - ½kx²
  → mẍ + kx = 0
```

## 23.2 Hamiltonian Mechanics

```
Hamiltonian: H = Σp_i·q̇_i - L = T + V (for conservative systems)
Hamilton's equations:
  q̇_i = ∂H/∂p_i
  ṗ_i = -∂H/∂q_i
Conservation: if ∂H/∂q_i = 0 → p_i conserved (cyclic coordinate)
Phase space: (q_i, p_i)
Liouville's theorem: phase space volume is conserved
```

## 23.3 Action & Variational Principle

```
Action: S = ∫L dt
Principle of least action: δS = 0
Hamilton's principle gives Euler-Lagrange equations
Poisson bracket: {A,B} = Σ(∂A/∂q_i·∂B/∂p_i - ∂A/∂p_i·∂B/∂q_i)
{q_i, p_j} = δ_ij,  {q_i,q_j} = 0,  {p_i,p_j} = 0
dA/dt = {A,H} + ∂A/∂t
```

## 23.4 Central Force Problems

```
Effective potential: U_eff = U(r) + L²/(2mr²)
Orbit equation: d²u/dθ² + u = -m/(L²u²)·F(1/u)  where u = 1/r
For gravity (F = -GM/r²):
  d²u/dθ² + u = GMm²/L²
  Solution: u = GMm²/L²(1+ecosθ) = 1/r
  → r = L²/(GMm²)/(1+ecosθ)  [conic section]
  e < 1: ellipse, e = 0: circle, e = 1: parabola, e > 1: hyperbola
```

---

# 24. Plasma Physics & MHD Basics

## 24.1 Plasma Parameters

```
Debye length: λ_D = √(ε₀kT/(ne²))
Condition for plasma: system size L >> λ_D
Plasma frequency: ω_p = √(ne²/(ε₀m_e))
Cyclotron frequency: ω_c = qB/m
Plasma parameter: Λ = n·λ_D³ >> 1
Collision frequency: ν_ei ≈ n·e⁴·ln(Λ)/(ε₀²m_e½(kT)^(3/2))
```

## 24.2 MHD Equations

```
∂ρ/∂t + ∇·(ρv⃗) = 0          [continuity]
ρ(∂v⃗/∂t + v⃗·∇v⃗) = J⃗×B⃗ - ∇P  [momentum: Lorentz + pressure]
E�� + v⃗×B⃗ = ηJ⃗               [Ohm's law in MHD]
∂B⃗/∂t = ∇×(v⃗×B⃗) + η∇²B⃗    [induction equation]
Magnetic pressure: P_B = B²/(2μ₀)
Alfvén speed: v_A = B/√(μ₀ρ)
```

---

# 25. Physical Constants & Conversion Factors

## 25.1 Fundamental Constants

```
Speed of light:              c = 2.998×10⁸ m/s ≈ 3×10⁸ m/s
Planck's constant:           h = 6.626×10⁻³⁴ J·s
Reduced Planck:              ℏ = 1.055×10⁻³⁴ J·s
Boltzmann constant:          k_B = 1.381×10⁻²³ J/K
Avogadro's number:           N_A = 6.022×10²³ mol⁻¹
Gas constant:                R = 8.314 J/(mol·K)
Elementary charge:           e = 1.602×10⁻¹⁹ C
Electron mass:               m_e = 9.109×10⁻³¹ kg = 0.511 MeV/c²
Proton mass:                 m_p = 1.673×10⁻²⁷ kg = 938.3 MeV/c²
Neutron mass:                m_n = 1.675×10⁻²⁷ kg = 939.6 MeV/c²
Gravitational constant:      G = 6.674×10⁻¹¹ N·m²/kg²
Permittivity of free space:  ε₀ = 8.854×10⁻¹² F/m
Permeability of free space:  μ₀ = 4π×10⁻⁷ T·m/A = 1.257×10⁻⁶ T·m/A
Coulomb's constant:          k = 1/(4πε₀) = 8.99×10⁹ N·m²/C²
Stefan-Boltzmann:            σ = 5.67×10⁻⁸ W/(m²·K⁴)
Wien's constant:             b = 2.898×10⁻³ m·K
Bohr radius:                 a₀ = 0.529×10⁻¹⁰ m = 0.529 Å
Rydberg constant:            R_∞ = 1.097×10⁷ m⁻¹
Fine structure constant:     α = e²/(4πε₀ℏc) = 1/137.036
Compton wavelength:          λ_C = 2.426×10⁻¹² m
Magnetic flux quantum:       Φ₀ = h/(2e) = 2.068×10⁻¹⁵ Wb
Faraday constant:            F = N_A·e = 96485 C/mol
Atomic mass unit:            1 amu = 1.661×10⁻²⁷ kg = 931.5 MeV/c²
```

## 25.2 Astronomical Constants

```
Mass of Earth:          M_E = 5.972×10²⁴ kg
Radius of Earth:        R_E = 6.371×10⁶ m
Mass of Sun:            M_☉ = 1.989×10³⁰ kg
Radius of Sun:          R_☉ = 6.96×10⁸ m
Luminosity of Sun:      L_☉ = 3.85×10²⁶ W
Earth-Sun distance:     1 AU = 1.496×10¹¹ m
1 light-year:           1 ly = 9.461×10¹⁵ m
1 parsec:               1 pc = 3.086×10¹⁶ m = 3.26 ly
g (surface Earth):      g = 9.81 m/s²
Hubble constant:        H₀ ≈ 70 km/s/Mpc
```

## 25.3 Energy Conversion Factors

```
1 eV = 1.602×10⁻¹⁹ J
1 MeV = 10⁶ eV = 1.602×10⁻¹³ J
1 erg = 10⁻⁷ J
1 calorie = 4.186 J
1 kWh = 3.6×10⁶ J
1 amu·c² = 931.5 MeV
k_BT at 300 K ≈ 0.026 eV = 1/40 eV
hc = 1240 eV·nm = 12400 eV·Å
ℏc = 197.3 MeV·fm = 197.3 eV·nm
```

## 25.4 Pressure Conversions

```
1 atm = 101325 Pa = 1.01325 bar = 760 mmHg = 760 torr
1 Pa = 1 N/m²
1 bar = 10⁵ Pa
1 psi = 6894.76 Pa
```

---

# Appendix A: Important Olympiad Tricks & Shortcuts

## A.1 Dimensional Analysis Tricks

```
When in doubt, check dimensions!
If a formula has unknown constants, dimensional analysis often reveals them.
Buckingham π theorem: n variables, k fundamental dimensions → n-k dimensionless groups
```

## A.2 Approximations to Remember

```
For small x:
  sin(x) ≈ x - x³/6
  cos(x) ≈ 1 - x²/2
  tan(x) ≈ x
  e^x ≈ 1 + x
  ln(1+x) ≈ x
  (1+x)^n ≈ 1 + nx
  1/√(1+x) ≈ 1 - x/2
  √(1+x) ≈ 1 + x/2

Pendulum period correction: T ≈ 2π√(L/g)(1 + θ₀²/16)
Relativistic for v << c: γ ≈ 1 + v²/2c²
```

## A.3 Problem-Solving Strategy

```
1. Identify the type of problem (mechanics, EM, optics, etc.)
2. Draw a clear diagram
3. List known and unknown quantities with units
4. Choose appropriate reference frame
5. Write down relevant conservation laws
6. Write equations from fundamental principles
7. Solve systematically
8. Check dimensions and limiting cases
9. Verify numerical answer is physically reasonable
```

## A.4 Common Olympiad Problem Types

```
• Energy methods (avoid forces when possible)
• Virtual work / virtual displacement
• Center of mass frame analysis
• Symmetry arguments
• Limiting cases (v→0, v→c, m→∞, etc.)
• Scaling arguments
• Equivalent circuit analysis
• Method of images (electrostatics)
• Inertial vs non-inertial frames
• Phase diagrams in thermodynamics
```

---

# Appendix B: Quick Formula Sheets by Topic

## B.1 Mechanics Quick Reference

```
v = u + at              F = ma               p = mv
v² = u² + 2as          W = F·d·cosθ         KE = ½mv²
s = ut + ½at²          P = Fv               PE = mgh
τ = Iα                  L = Iω               KE_rot = ½Iω²
a_c = v²/r             T = 2π/ω             F_gravity = GMm/r²
v_e = √(2gR)           T_orbit = 2π√(r³/GM) v_orb = √(GM/r)
```

## B.2 Electromagnetism Quick Reference

```
F = kq₁q₂/r²          E = kq/r²            V = kq/r
F = qE                  τ = pE sinθ          U = -pE cosθ
C = Q/V = ε₀A/d        U_cap = ½CV²         V = IR
F = qvB sinθ           F = BIL sinθ          B = μ₀I/(2πr)  [wire]
B = μ₀nI  [solenoid]   ε = -dΦ/dt           L = μ₀n²Al
ε = -L dI/dt            U_ind = ½LI²         Z = √(R²+(X_L-X_C)²)
c = 1/√(μ₀ε₀)          I = ½ε₀cE₀²         P = εσT⁴
```

## B.3 Optics Quick Reference

```
1/v + 1/u = 1/f        m = -v/u             1/f = (n-1)(1/R₁-1/R₂)
n₁sinθ₁ = n₂sinθ₂     sinθ_c = n₂/n₁       nλ = dsinθ  [grating]
y = nλD/d  [YDSE]      β = λD/d  [fringe]   r_n = √(nλR)  [Newton's rings]
asinθ = mλ  [slit min] λ_max·T = b          θ_min = 1.22λ/D
I = I₀cos²θ  [Malus]  tanθ_B = n  [Brewster]
```

## B.4 Modern Physics Quick Reference

```
E = hf = hc/λ          p = h/λ = E/c        KE_max = hf - φ
λ = h/p  [de Broglie]  Δx·Δp ≥ ℏ/2          Δλ = λ_C(1-cosθ)  [Compton]
r_n = n²a₀/Z           E_n = -13.6Z²/n² eV  1/λ = RZ²(1/n₁²-1/n₂²)
N = N₀e^(-λt)          T₁/₂ = 0.693/λ       BE = Δm·c²
E� = p²c² + m₀²c⁴     KE = (γ-1)m₀c²       L = L₀/γ
t = γt₀                γ = 1/√(1-v²/c²)
```

---

# Appendix C: Advanced Topics for IPhO

## C.1 Nonlinear Dynamics

```
Logistic map: x_{n+1} = rx_n(1-x_n)
Period doubling bifurcations at r = 3, 3.449, 3.544, ...
Onset of chaos at r_∞ ≈ 3.5699...
Feigenbaum constant: δ = 4.669...
Lyapunov exponent: λ = lim(n→∞)(1/n)·Σln|df/dx|
```

## C.2 Quantum Mechanics Basics (For Context)

```
Schrödinger equation: iℏ∂ψ/∂t = Ĥψ
Time-independent: Ĥψ = Eψ
Particle in a box (1D):
  ψ_n = √(2/L)·sin(nπx/L)
  E_n = n²π²ℏ²/(2mL²) = n²h²/(8mL²)
Harmonic oscillator: E_n = (n + ½)ℏω   [n = 0,1,2,...]
Hydrogen atom: E_n = -13.6/n² eV
Uncertainty: ΔE·Δt ≥ ℏ/2, Δx·Δp ≥ ℏ/2
Expectation value: <A> = ∫ψ*Âψ dV
Probability: P = |ψ|²dV
Normalization: ∫|ψ|²dV = 1
```

## C.3 Statistical Mechanics

```
Boltzmann factor: P_i = e^(-E_i/kT)/Z
Partition function: Z = Σe^(-E_i/kT)
Average energy: <E> = -∂lnZ/∂β   [β = 1/kT]
Entropy: S = -k_B·Σ(P_i·lnP_i) = k_B·lnΩ
Free energy: F = -kT·lnZ = U - TS
Gibbs free energy: G = H - TS = F + PV
Chemical potential: μ = ∂F/∂N|_{T,V}
Bose-Einstein distribution: <n_i> = 1/(e^((E_i-μ)/kT) - 1)
Fermi-Dirac distribution: <n_i> = 1/(e^((E_i-μ)/kT) + 1)
Maxwell-Boltzmann: <n_i> = e^((μ-E_i)/kT)
```

## C.4 Additional Mechanics Formulas

```
Moment of inertia of ellipsoid about major axis: I = m(b²+c²)/5
Moment of inertia of torus about axis: I = m(R² + 3r²/4)   [R = major, r = minor radius]
Virial theorem: <KE> = -½<PE>   [bound gravitational systems]
Virial theorem (ideal gas): PV = NkT = 2<KE>/3
Lami's theorem: If 3 concurrent coplanar forces in equilibrium:
  F₁/sin α = F₂/sin β = F₃/sin γ   [where α,β,γ are angles between forces]
D'Alembert's principle: Σ(F_i - m_i·a_i) = 0
Virtual work principle: ΣF_i·δr_i = 0   [in equilibrium]
```

## C.5 Elasticity

```
Young's modulus: Y = stress/strain = (F/A)/(ΔL/L)
Bulk modulus: B = -V(dP/dV) = P/(ΔV/V)
Rigidity (Shear) modulus: G = shear stress/shear strain = (F/A)/tanφ
Poisson's ratio: ν = -lateral strain/longitudinal strain = -(Δr/r)/(ΔL/L)
Relation: Y = 3B(1-2ν) = 2G(1+ν)
Elastic PE per unit volume: u = ½·stress·strain = stress²/(2Y)
Bending of beam: R = YI/(M)   [R = radius of curvature, M = bending moment, I = second moment of area]
For rectangular beam: I = bd³/12
Deflection of cantilever: δ = WL³/(3YI)
Deflection of beam (center load): δ = WL³/(48YI)
```

## C.6 Optics Advanced

```
Fermat's principle: light takes path of stationary optical path length
Optical path length: OPL = ∫n ds
ABCD matrix method for optical systems:
  [y₂]   [A B][y₁]
  [θ₂] = [C D][θ₁]
Free propagation (length d): M = [1 d; 0 1]
Thin lens (focal length f): M = [1 0; -1/f 1]
System: M_total = M_n...M_2·M_1
Huygens' principle: each point of a wavefront is a source of secondary wavelets
Fresnel zones: path diff = λ/2 between consecutive zones
Coherence length: l_c = λ²/Δλ
Coherence time: t_c = l_c/c
Fabry-Perot etalon: free spectral range = λ²/2nd
Finesse: F = π√R/(1-R)
```

---

# Appendix D: Error Analysis

## D.1 Types of Errors

```
Systematic error: consistent offset (calibration error, parallax)
Random error: statistical fluctuation
Absolute error: Δa
Relative error: Δa/a
Percentage error: (Δa/a) × 100%
```

## D.2 Error Propagation

```
If Z = A + B: ΔZ = ΔA + ΔB  [absolute errors add]
If Z = A - B: ΔZ = ΔA + ΔB  [absolute errors add]
If Z = A × B or Z = A/B: ΔZ/Z = ΔA/A + ΔB/B  [relative errors add]
If Z = A^n: ΔZ/Z = n·ΔA/A
If Z = A^m·B^n·C^p: ΔZ/Z = |m|ΔA/A + |n|ΔB/B + |p|ΔC/C
Standard deviation: σ = √(Σ(xᵢ-x̄)²/(n-1))
Standard error of mean: σ_mean = σ/√n
```

---

# Appendix E: Olympiad Problem Categories & Key Strategies

## E.1 Mechanics Problems

```
ENERGY METHOD: Use when forces vary with position; avoid solving F=ma directly
CENTER OF MASS: Simplifies multi-body problems
ROTATING FRAME: Add centrifugal (-mω²r) and Coriolis (-2mω×v) pseudo-forces
LAGRANGIAN: Use for complex constraints; systematically gives equations of motion
VIRTUAL WORK: For static equilibrium with constraints
```

## E.2 Electrostatics Strategies

```
METHOD OF IMAGES: Grounded conductor → image charges (e.g., charge +q at d from plane → image -q at -d)
SUPERPOSITION: Build complex fields from simple ones
GAUSS'S LAW: Use when high symmetry (spherical, cylindrical, planar)
ENERGY METHODS: Use U = ½ε₀∫E²dV or U = ½CV² for force calculations
POTENTIAL FIRST: Often easier to find V then get E⃗ = -∇V
```

## E.3 Optics Strategies

```
FERMAT'S PRINCIPLE: Minimize/maximize optical path length
RAY TRACING: Use geometry with sign conventions carefully
WAVE OPTICS: Path difference determines interference
DIFFRACTION: Treat each slit element as secondary source
THIN FILM: Track phase changes at interfaces
```

## E.4 Thermodynamics Strategies

```
IDENTIFY PROCESS: Isothermal/adiabatic/isochoric/isobaric
ENTROPY: Calculate ΔS for each part of cycle
EFFICIENCY: η = W/Q_in for any engine
CARNOT: Upper bound on efficiency
PV DIAGRAM: Area = work done by system
PARTITION FUNCTION: Fundamental in statistical mechanics
```

---

*This README contains comprehensive physics theory and 2000+ formulas for Physics Olympiad preparation at the 12th standard / IPhO level.*

*Topics covered: Classical Mechanics, Rotational Mechanics, Gravitation, Fluid Mechanics, Oscillations, Waves, Thermodynamics, Electrostatics, Current Electricity, Magnetism, Electromagnetic Induction, AC Circuits, Electromagnetic Waves, Ray Optics, Wave Optics, Modern Physics, Atomic Physics, Nuclear Physics, Semiconductor Physics, Special Relativity, Astrophysics, and Advanced Topics.*

---
**Prepared for IPhO / Physics Olympiad | Class 12 Level**