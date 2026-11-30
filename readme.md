## Motivational part

Fundamental contradictions within special and general relativity can by described in 4 distinct experiments and alternating speed function of light, described as 

    V_light(t) = V + Vamp*e**(s*t), 
    
where s - is the function, describing rate of change of speed of light, and t is time. Optimization of the function s with a goal of achieving minimal sum of errors for each experiment beyond instrumental detection - is the solution of paradoxes of those 4 experiments and a description of real formula of a speed of light

Description of speed of light as V*e**(s*t) is equivalent in its logic with a description of a classical string, where, instead of coordinate and speed causing acceleration - it's speed difference and acceleration difference causing a jerk.

So, by the analogy with a spring, we assume light move with a constant acceleration, if environment doesn't affect it with a jerk.

Space has a scalar field for a speed of light in this direction, and a vector field of acceleration: local light speed and local light acceleration. Both defined by the gravity. Speed of light is defined by a gravitational potential, acceleration of light is defined by gravitational force per mass in the point. Light, moving through this region with constant acceleration, experiencing jerk, caused by difference in photon and point acceleration, and photon and point speed. Coefficients for both deltas, which generate jerk, are defined by formula s = a + bj, which is the goal of this research.

4 experiments, which described earlier, are divided by 2 groups in 2 experiments in each. One group is for special relativity, another for general relativity.

Group for special relativity consist of Michelson–Morley experiment and de Sitter double star experiment. In both cases, light emitted from a moving source, moving with a speed V_source. Let's assume, light emmited from a moving source, emitted as ballistic light, with final speed as 
    
    V_light = V_source + c * ( 1 - (V_source/c)**2)**0.5.
    
So light emitted in semi-ballistic way, with a "penalty", caused by a speed relative to ether.

Two experiments theoretical results are the closest to empirical ones, if, in Michelson–Morley experiment experiment, light continue to move with the speed of the emition. In contradiction, second experiment only getting close to the observable results, if light move with a speed c, completely ignoring additional speed, caused by semi-ballistic emition.

## 1 Experiment. Michelson–Morley experiment

Let's describe first experiment. If speed of light is described as Vamp*e**(s*t), it leads to a question of numerical value of Vamp. It's value is equal to a difference between a speed of light, defined in the point, and actual speed  of the photon.

So, if actual speed of photon is 

    V_source + c * ( 1 - (V_source/c)**2)**0.5, 
    
and speed of light in the point is c, so 

    Vamp = V_source + c * ( 1 - (V_source/c)**2)**0.5 - c = V_source + c * ( ( 1 - (V_source/c)**2)**0.5 - 1 )

So, actual speed of the photon can be described as 

    V_photon = c + ( V_source + c * ( ( 1 - (V_source/c)**2)**0.5 - 1 ) ) * e**(s*t).

By looking at the formula, we can assume ( V_source + c * ( ( 1 - (V_source/c)**2)**0.5 - 1 ) ) * e**(s*t) describing a speed of photon relative to an abstract photon, which moving with a speed c.

By integration, we can find a coordinate difference between real and abstract photons. 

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

## 2 Experiment. de Sitter double star experiment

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
## 3 Experiment.  Stationary Michelson–Morley equipment in universal acceleration field

First experiment resembling a Michelson–Morley experiment, but for gravitational acceleration. We assume stationary system emitting light and interacting with ether acceleration. We assume light inherit the acceleration of the source in ballistic manner, so for stationary equipment acceleration for light would be zero. 

Let's assume, what if light is non-accelerated in the ether, which itself accelerating in the opposite direction, we can assume ether to be non-accelerated and light moving with a constant acceleration relative to ether.

So we get a situation, then, in the moment of emission, light moving with the same speed as local ether dictate, but with acceleration relative to it.

If we return to the analogy with a spring, this situation is equivalent on mass having a speed in the zero coordinate. To have an ability to describe a coordinate as x_amp**e(s*t0), we need to find x_amp and t0 for specific s, which will lead an x to be zero and V to be a specific value in the t0 moment.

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

should be equal initial acceleration of light relative to ether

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
## 4 experiment. Eddington experiment

In this version on Eddington experiment we will work on the assumption what light, emitted by some stationary source (for example star), travel in full syncronization with an acceleration of the local ether. Only instead of using gravitational lensing mechanic, we put light in the straight line in the universal acceleration vector field

So, as in the experiment 3, we find V_dif and t0 the same way.

Also, we find t as the result of solving the equation

    -light_acceleration/2 * t**2 + c*t - L_edd = 0

where L_edd is the distance, on which light experience acceleration. To be in sync with original experiment, we may assume this distance to be light minutes, since it's the distance light travel in the most dense gravitational acceleration area.

    t = ( -c + (c**2 - 2 * light_acceleration * L_edd)**0.5 ) / -light_acceleration =
    = ( c - (c**2 - 2 * light_acceleration * L_edd)**0.5 ) / light_acceleration

The same way, x_dif will be

    x_dif = V_dif / s * ( e**(s*(t - t0)) - e**(s * -t0) )

And difference in distance between two border scenarios of light behavior is

    dx_scenarios = light_acceleration/2 * t**2

So we assume zero x_dif to be the best case scenario, we can calculate relative error as

    relative_error_4 = x_dif / dx_scenarios = 2 / (light_acceleration * t**2) * (V_dif / s) * ( e**(s*(t - t0)) - e**(s * -t0) ) 

Real part of this result is the relative error, which should be optimized to a minimal value

================================================================================================================================================

Optimization of the function and coefficients

Now we can optimize the result of the function to the minimal value

    optimization_error(s) =  relative_error_1.real** 2 + relative_error_2.real**2 + relative_error_3.real**2 + relative_error_4.real**2

and get s as 

    s = -a - bj

Which give the smallest possible error for all 4 experiments simultaneously in a single constantly accelerated light, interacting with the local ether by determined rules.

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

