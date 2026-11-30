================================================================================================================================================
Motivational part

Fundamental contradictions within special and general relativities can by described in 4 distinc experiments and alterating speed function of light, described as 

    V_light(t) = V + Vamp*e**(s*t), 
    
where s - is the function, describing rate of change of speed of light, and t is time. Optimization of the function s with a goal of achieving minimal sum of errors for each experiment beyond instrumental detection - is the solution of paradoxes of those 4 experiments and a desription of real formula of a speed of light

Description of speed of light as V*e**(s*t) is equvalent in its logic with a desription of a classical string, where, instead of coordinate and speed causing acceleration - it's speed difference and acceleration difference causing a jerk.

So, by the analogy with a spring, we assume light move with a constant acceleration, if enviroment doesn't affect it with a jerk.

Space has a scalar field for a speed of light in this direction, and a vector field of acceleration: local light speed and local light acceleration. Both defined by the gravity. Speed of light is defined by a gravitational potential, acceleration of light is defined by gravitational force per mass in the point. Light, moving throuhgh this region with constant acceleration, experiencing jerk, caused by difference in photon and point acceleration, and photon and point speed. Coefficients for both deltas, which generate jerk, are defined by formula s = a + bj, which is the goal of this research.

4 experiments, which described earlier, are divided by 2 groups in 2 experiments in each. One group is for special relativity, another for general relativity.

Group for special relativity consist of Michelson–Morley experiment and de Sitter double star experiment. In both cases, light emitted from a moving source, moving with a speed V_source. Let's assume, light emmited from a moving source, emitted as ballistic light, with final speed as 
    
    V_light = V_source + c * ( 1 - (V_source/c)**2)**0.5.
    
So light emitted in semi-ballistic way, with a "penalty", caused by a speed relative to ether.

Two experiments theoretical results are the closest to empirical ones, if, in Michelson–Morley experiment experiment, light continue to move with the speed of the emition. In contradiction, second experiment only getting close to the observable results, if light move with a speed c, completely ignoring additional speed, caused by semi-ballistic emition.

================================================================================================================================================
1 Experiment. Michelson–Morley experiment

Let's describe first experiment. If speed of light is described as Vamp*e**(s*t), it leads to a question of numerical value of Vamp. It's value is equal to a difference between a speed of light, defined in the point, and actual speed  of the photon.

So, if actual speed of photon is 

    V_source + c * ( 1 - (V_source/c)**2)**0.5, 
    
and speed of light in the point is c, so 

    Vamp = V_source + c * ( 1 - (V_source/c)**2)**0.5 - c = V_source + c * ( ( 1 - (V_source/c)**2)**0.5 - 1 )

So, actual speed of the photon can be described as 

    V_photon = c + ( V_source + c * ( ( 1 - (V_source/c)**2)**0.5 - 1 ) ) * e**(s*t).

By looking at the formula, we can assume ( V_source + c * ( ( 1 - (V_source/c)**2)**0.5 - 1 ) ) * e**(s*t) describing a speed of photon relative to an abstract photon, which moving with a speed c.

By integration, we can find a coorditane difference between real and abstract photons. 

    x_dif = V_dif/s * (e**(s*t) - 1)
    
where 

    V_dif = V_source + c * ( ( 1 - (V_source/c)**2)**0.5 - 1 )
    
which is a constant

To find t, we need to find a time, which will take a real photon to reach another wall of the equipment. Knowing L_equip, we can assume 

    t = c * ( ( 1 - (V_source/c)**2)**0.5 - 1 ) / L_equip

which is also constant.

We know, we difference in covered distance between real photon, if it sticks to its speed, and abstract photon, moving with a speed c, will be equal

    dx_scenarios = V_dif * t. 
    
Also, it's the  value of the ideal x_dif we have to assume in the end of the experiment.

So, to measure a relative error, we can use a formula 

    relative_error_1 = (x_dif - V_dif * t) / (V_dif * t) = x_dif / (V_dif * t) - 1 = 1/t * 1/s * (e**(s*t) - 1) - 1

Real part of this result is the relative error, which should be optimized to a minimal value

================================================================================================================================================

2 Experiment. de Sitter double star experiment

Since we assume photon should travel with a speed c in this experiment, time is 

    t = c / L_de_sitter
    
where L_de_sitter is the distance between star and Earth.

x_dif for this experiment is equvalent of the first one, 

    x_dif = V_dif/s * (e**(s*t) - 1). 
    
Difference with the first experinent is what we assume ideal x_dif to be zero, so relative error is 

    relative_error_2 = x_dif / (V_dif * t) = 1/t * 1/s * (e**(s*t) - 1)

Real part of this result is the relative error, which should be optimized to a minimal value

================================================================================================================================================

It were two experiments for special relativity. Another two experiments for general relativity are the same in principle, only working with ideal photon acceleration, instead of speed. 

================================================================================================================================================
3 Experiment.  Stationary Michelson–Morley equipment in universal acceleration field

First experiment resembling a Michelson–Morley experiment, but for gravitational acceleration. We assume stationary system emitting light and interacting with ether acceleration. We assume light inherit the acceleration of the source in ballistic manner, so for stationary equipment acceleration for light would be zero. 

Let's assume, what if light is non-accelerated in the ether, which itself accelerating in the opposite direction, we can assume ether to be non-accelerated and light moving with a constant acceleration relative to ether.

So we get a situation, then, in the moment of emission, light moving with the same speed as local ether dictate, but with acceleration relative to it.

If we return to the analogy with a spring, this sutiation is equvalent on mass having a speed in the zero coordinate. To have an ability to describe a coordinate as x_amp**e(s*t0), we need to find x_amp and t0 for specific s, which will lead an x to be zero and V to be a specific value in the t0 moment.

Continue this analogy, we need to find V_amp and t0, which lead to V_dif = 0 and a_dif = a in the t0 moment.

Using those steps

        sigma = s.real
        omega = s.imag

        b = (sigma * light_dv - light_acceleration) / omega
        X = complex(light_dv, b)

        mod_X = abs(X)
        phi = cmath.phase(X)          # arg(X) ∈ (-π, π]

        t0 = -phi / omega
        V_dif  = mod_X * cmath.exp(sigma * t0)

We can recover

    light_dv = V_dif * np.exp(s*(-t0)), 
    
should be zero, and 

    light_acceleration =  V_dif * s * np.exp(s*(-t0))

shold be equal initial acceleration of light relative to ether

Now we can find a x_dif relative to an abstract photon, which obey a local ether acceleration. It would be

    x_dif = V_dif / s * ( e**(s*(t - t0)) - e**(s * -t0) )

Time of the experimet would be

    t = L_equip / c

Difference in distance between two scenarios : light ignoring acceleration speed and fully obeying it is 

    dx_scenarios = light_acceleration/2 * t**2

And again, we except the ideal case to be x_dif = dx_scenarios, so

    relative_error_3 = (x_dif - dx_scenarios) / dx_scenarios = x_dif / dx_scenarios - 1 =
    = 2 / (light_acceleration * t**2) * (V_dif / s) * ( e**(s*(t - t0)) - e**(s * -t0) ) - 1

Real part of this result is the relative error, which should be optimized to a minimal value

================================================================================================================================================
4 experiment. Eddington experiment

In this version on Eddington experiment we will work on the assumption what light, emitted by some stationary source (for example star), travel in full syncronization with an acceleration of the local ether. Only instead of using gravitational lensing mechanic, we put light in the straight line in the universal acceleration vector field

So, as in the experiment 3, we find V_dif and t0 the same way.

Also, we find t as the result of solving the equation

    -light_acceleration/2 * t**2 + c*t - L_edd = 0

where L_edd is the distance, on which light experience acceleration. To be in sync with original experiment, we may assume this distance to be light minutes, since it's the distance light travel in the most dence gravitational acceleration area.

    t = ( -c + (c**2 - 2 * light_acceleration * L_edd)**0.5 ) / -light_acceleration =
    = ( c - (c**2 - 2 * light_acceleration * L_edd)**0.5 ) / light_acceleration

The same way, x_dif will be

    x_dif = V_dif / s * ( e**(s*(t - t0)) - e**(s * -t0) )

And difference in distance between two border scenarios of light behavior is

    dx_scenarios = light_acceleration/2 * t**2

So we assume zero x_dif to be the best case scenarion, we can calculate realtive error as

    relative_error_4 = x_dif / dx_scenarios = 2 / (light_acceleration * t**2) * (V_dif / s) * ( e**(s*(t - t0)) - e**(s * -t0) ) 

Real part of this result is the relative error, which should be optimized to a minimal value

================================================================================================================================================

Optimization of the function and coefficients

Now we can optimize the result of the function to the minimal value

    optimization_error(s) =  relative_error_1.real** 2 + relative_error_2.real**2 + relative_error_3.real**2 + relative_error_4.real**2

and get s as 

    s = -a - bj

Which give the smallest possible error for all 4 experiments simultaniously in a single constantly accelerated light, interacting with the local ether by determined rules.

Now, by definition of V_light = V_dif*e**(s*t), we can write an equation

    m * jerk = -mu * (light_acceleration - ether_acceleration) - k * (light_speed - ether_light_speed)

or

    m * s**2 * e**(s * t) = -mu * s * e**(s * t) - k * e**(s * t)
    
    e**(s * t) * (m * s**2 + mu * s +  k) = 0

    m * s**2 + mu * s +  k = 0

    D = mu**2 - 4 * m * k

    s = (- mu +- (mu**2 - 4 * m * k)**0.5 ) / (2 * m)

    s = - mu / (2 * m)  +- j (k/m - 1/4 * (mu/m)**2 )**0.5

so, if m = 1

    mu = a * 2 * m = 2 * a

and

    k/m - 1/4 * (mu/m)**2 = b**2

    k = (b**2 + 1/4 * (mu/m)**2) * m = b**2 + 1/4 * mu**2 = b**2 + 1/4 * 4 * a**2 = b**2 + a**2

So, formula for light simulation is

    jerk = -2 * a * (light_acceleration - ether_acceleration) - (b**2 + a**2) * (light_speed - ether_light_speed)

    x_new = x + light_speed * dt + light_acceleration * dt**2 / 2 + jerk * dt**3 / 6
    light_speed_new = light_speed + light_acceleration*dt + jerk * dt**2 / 2
    light_acceleration_new = light_acceleration + jerk * dt



================================================================================================================================================

Field 1/r^n as an approximation for idealistic solution

We solved the problem for ideal situation, in which light emitted with a ballistic properties of the source, but almost immediatelly goes to the enviroment, controlled by an outside body. It's, for example, a planet in Michelson–Morley experiment experiment, or orbital speed around the center of the galaxy in de Sitter double star experiment, or enviroment dictated by the star, doing gravitational lensing, in Eddington experiment.

To get mathematically close to this idealistic conditions, we habe to use a filed, which decaying with a 1/r^n rate, where r is a distance between a center of the source of the field, and n is a rate of decay.

For classical gravitational and electromagnetic fields, n = 2, but such n is not ideal for the conditions we described.

Lets assume, each object with mass create a filed 

    F = K * M/r^n, 
    
where K is a constant value, like G=6.67e-11 for gravitational field, r is the distance to a point from a center of the mass, and n is a range of decay of the field.

LEt's assume, every point of mass prefer to drag ether with it's own speed, so final speed and acceleration of the ether in the point decided as an average of all "votes" of objects.

If each mass generate field F_i, and each mass move in ether with Vi speed, we can calculate the resulting speed in the point as

    Vres = Sum(F_i * V_i) / Sum(F_i)

We can i K = 1, since it can be removed from  both upper and lower part, so gonna ignore it from now on

Intuitively clear, what if n = 2, no amount of expanding and collapsing the mass into a single point will make a difference to a final result, expect if expended mass expend beyond the point itself. But if n < 2, otherwise equal by mass, but highly consentrated masses, getting a bigger share of impact for final Vres. In the opposite, if n > 2, highly consentrated masses losing their amount of impact on the Vres.

So to work with such field as we do with classical gravitational or magnetic fields, we need some K_comp compenstaional coefficient, which will make formula

    F = K_comp * M/distance^n

Give us the same result from integration of the whole mass without K_comp, and from a mass-point with K_comp

Such formula is

    z = (radius / distance) ** 2
    a = n / 2 - 1
    b = (n - 1) / 2

    K_comp = 2F1(a, b, 2.5, z) + (n - 2) / 5 * z * 2F1(a + 1, b + 1, 3.5, z)

Where radius is a radius of a spherical mass, distance is the distance from it's center, and n is the rate of decay of the field

You can test this coefficient in test_field_correction_formula.py file, where I compare classical integration approach and approach with a K_comp coefficient.

Derivation of this formula in a separate readme_k_comp_derivation.md file

Now we can formulate 4 specific cases, find a real speed of the ether in this point, find a error, and optimize n in such a way, so sum of quadratic errors would be minimal.

Our configuration would consist of a stationary single-point black hole, V_black_hole = 0, with radius R_black_hole, and mass M_black_hole simulating the center of the galaxy, star in orbit of this black hole with a speed V_star on distance R_star_galaxy_center, and mass M_star, with R_star radius and equipment, moving relative to a surface of a star with a speed V_equip on some relatively small distance D_eqip_to_srar_surface from the surface of the star, and R_equip radius (we assume equipment is spherical), and mass M_equip.

Length of the equipment is L_equip. Length of the distance light has to travel to another star L_between_stars

4 edge-cases we are interested in are :

1. Point is near the equipment, on the distance dx_1 from it. Distance from point to star is D_eqip_to_srar_surface + R_star, distance from a point to galaxy center is R_black_hole + D_distance_black_hole_surface_to_star. Desired ether speed is V_equip

2. Point inside the equipment, but far enough, so star dictate the speed of the ether. Distance from point to equipment is 0.01 * L_equip. Distance from point to star is D_eqip_to_srar_surface + R_star, distance from a point to galaxy center is R_black_hole + D_distance_black_hole_surface_to_star. Desired ether speed is V_star

3. Point of a half-way for light, traveling to another star. Speed of the star still should dictate the speed of the ther. Distance from point to equipment is 0.5 * L_between_stars, Distance from point to star is 0.5 * L_between_stars, distance from a point to galaxy center is R_black_hole + D_distance_black_hole_surface_to_star. Desired ether speed is V_star

4. Point of equal removal from a star and from a galaxy center D_equal_removal. Speed of the galaxy core still should dictate the speed of the ether. Distances from point to equipment, from point to the star, and from point to galaxy core are all equal to D_equal_removal. Desired ether speed is V_black_hole

================================================================================================================================================

Experiment 1. Point is infinetly near the equipment

n = const
a = n / 2 - 1
b = (n - 1) / 2

V1 = V_equip
M1 = M_equip
radius_1 = R_equip
distance_1 = R_equip + dx_1
z1 = (radius_1 / distance_1)**2
K_comp_1 = 2F1(a, b, 2.5, z1) + (n - 2) / 5 * z1 * 2F1(a + 1, b + 1, 3.5, z1)
F1 =  K_comp_1 * M1/distance_1^n

V2 = V_star
M2 = M_star
radius_2 = R_star
distance_2 = D_eqip_to_srar_surface + R_star
z2 = (radius_2 / distance_2)**2
K_comp_2 = 2F1(a, b, 2.5, z2) + (n - 2) / 5 * z2 * 2F1(a + 1, b + 1, 3.5, z2)
F2 =  K_comp_2 * M2/distance_2^n

V3 = V_black_hole
M3 = M_black_hole
radius_3 = R_black_hole
distance_3 = R_black_hole + D_distance_black_hole_surface_to_star
z3 = (radius_3 / distance_3)**2
K_comp_3 = 2F1(a, b, 2.5, z3) + (n - 2) / 5 * z3 * 2F1(a + 1, b + 1, 3.5, z3)
F3 =  K_comp_3 * M3/distance_3^n

V_res_1 = (F1 * V1 + F2 * V2 + F3 * V3) / (F1 + F2 + F3)

error_1 = V_res_1 - V_equip


================================================================================================================================================

Experiment 2. Point is on 0.01 of equipment length

n = const
a = n / 2 - 1
b = (n - 1) / 2

V1 = V_equip
M1 = M_equip
L_equip = const
radius_1 = R_equip
distance_1 = R_equip + 0.01 * L_equip
z1 = (radius_1 / distance_1)**2
K_comp_1 = 2F1(a, b, 2.5, z1) + (n - 2) / 5 * z1 * 2F1(a + 1, b + 1, 3.5, z1)
F1 =  K_comp_1 * M1/distance_1^n

V2 = V_star
M2 = M_star
radius_2 = R_star
distance_2 = D_eqip_to_srar_surface + R_star
z2 = (radius_2 / distance_2)**2
K_comp_2 = 2F1(a, b, 2.5, z2) + (n - 2) / 5 * z2 * 2F1(a + 1, b + 1, 3.5, z2)
F2 =  K_comp_2 * M2/distance_2^n

V3 = V_black_hole
M3 = M_black_hole
radius_3 = R_black_hole
distance_3 = R_black_hole + D_distance_black_hole_surface_to_star
z3 = (radius_3 / distance_3)**2
K_comp_3 = 2F1(a, b, 2.5, z3) + (n - 2) / 5 * z3 * 2F1(a + 1, b + 1, 3.5, z3)
F3 =  K_comp_3 * M3/distance_3^n

V_res_2 = (F1 * V1 + F2 * V2 + F3 * V3) / (F1 + F2 + F3)

error_2 = V_res_2 - V_star

================================================================================================================================================

Experiment 3. Point of a half-way for light, traveling to another star

n = const
a = n / 2 - 1
b = (n - 1) / 2

V1 = V_equip
M1 = M_equip
L_between_stars = const
radius_1 = R_equip
distance_1 = R_star + 0.5 * L_between_stars
z1 = (radius_1 / distance_1)**2
K_comp_1 = 2F1(a, b, 2.5, z1) + (n - 2) / 5 * z1 * 2F1(a + 1, b + 1, 3.5, z1)
F1 =  K_comp_1 * M1/distance_1^n

V2 = V_star
M2 = M_star
radius_2 = R_star
distance_2 = R_star + 0.5 * L_between_stars
z2 = (radius_2 / distance_2)**2
K_comp_2 = 2F1(a, b, 2.5, z2) + (n - 2) / 5 * z2 * 2F1(a + 1, b + 1, 3.5, z2)
F2 =  K_comp_2 * M2/distance_2^n

V3 = V_black_hole
M3 = M_black_hole
radius_3 = R_black_hole
distance_3 = R_black_hole + D_distance_black_hole_surface_to_star
z3 = (radius_3 / distance_3)**2
K_comp_3 = 2F1(a, b, 2.5, z3) + (n - 2) / 5 * z3 * 2F1(a + 1, b + 1, 3.5, z3)
F3 =  K_comp_3 * M3/distance_3^n

V_res_3 = (F1 * V1 + F2 * V2 + F3 * V3) / (F1 + F2 + F3)

error_3 = V_res_3 - V_star


================================================================================================================================================

Experiment 4. Point of equal removal from a star and from a galaxy center D_equal_removal

n = const
a = n / 2 - 1
b = (n - 1) / 2

V1 = V_equip
M1 = M_equip
radius_1 = R_equip
distance_1 = D_equal_removal
z1 = (radius_1 / distance_1)**2
K_comp_1 = 2F1(a, b, 2.5, z1) + (n - 2) / 5 * z1 * 2F1(a + 1, b + 1, 3.5, z1)
F1 =  K_comp_1 * M1/distance_1^n


V2 = V_star
M2 = M_star
radius_2 = R_star
distance_2 = D_equal_removal
z2 = (radius_2 / distance_2)**2
K_comp_2 = 2F1(a, b, 2.5, z2) + (n - 2) / 5 * z2 * 2F1(a + 1, b + 1, 3.5, z2)
F2 =  K_comp_2 * M2/distance_2^n


V3 = V_black_hole
M3 = M_black_hole
radius_3 = R_black_hole
distance_3 = D_equal_removal
z3 = (radius_3 / distance_3)**2
K_comp_3 = 2F1(a, b, 2.5, z3) + (n - 2) / 5 * z3 * 2F1(a + 1, b + 1, 3.5, z3)
F3 =  K_comp_3 * M3/distance_3^n

V_res_4 = (F1 * V1 + F2 * V2 + F3 * V3) / (F1 + F2 + F3)

error_4 = V_res_4 - V_black_hole
