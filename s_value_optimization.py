import cmath
import numpy as np
from scipy.optimize import differential_evolution, minimize
import time as tm

# speed of light
c = 3e8

# light year in meters
l_y = 9.4607e+15


def get_coeffs(s: complex):
    """m * jerk = -mu * (light_acceleration - ether_acceleration) - k * (light_speed - ether_light_speed)
    
Return m, mu, k    
""" 

    return 1, -2*s.real, s.real**2 + s.imag**2 


def get_v_amp_t0_eqiv(s: complex, light_dv : float, light_acceleration : float):
    sigma = s.real
    omega = s.imag

    b = (sigma * light_dv - light_acceleration) / omega
    X = complex(light_dv, b)

    mod_X = abs(X)
    phi = cmath.phase(X)          # arg(X) ∈ (-π, π]

    t0 = -phi / omega
    V_dif  = mod_X * cmath.exp(sigma * t0)

    return V_dif, t0


def find_optimal_s(
    re_bounds=(-1.0, 0.0),
    im_bounds=(-1.0, 0.0),
):
    """
This method is responsible to find an optimal s out of 4 experiments:
1. Michelson-Morley experiment
2. de Sitter double star experiment
3. Static Michelson-Morley experiment in gravitatioal field
4. Eddington experiment



    """
    

    def error_sr_michelson_morley(s, print_data : bool = False):
        """
Simulating Michelson Morley experiment. In this experiment we assume light should ignore ether, so final error should be x_dif - scenarios_dif_distance

Distance of the eqipment is L_small_sr = 1
Speed of the equipment relative to ether is V_small_sr = 100
        
        
"""
        L_small_sr = 1
        V_small_sr = 100
        b_small_sr = V_small_sr/c
        t_small_sr = L_small_sr/(c * (1 - b_small_sr**2)**0.5)
        k_small_sr = 1/t_small_sr

        if print_data:
            print("_"* 100)
            print(f"|||error special relativity michelson morley experiment|||")

            print(f"L                                                  : {L_small_sr}")

            print(f"complex function                                   : {s}")
            print(f"speed of the moving source                         : {V_small_sr}")
            b = V_small_sr / c
            speed_amplitude = c * ( (1 - b**2)**0.5 - 1 ) + V_small_sr
            print(f"speed amplitude                                    : {speed_amplitude}")
            print(f"time of the simulation                             : {t_small_sr}")



            x0_2 = speed_amplitude/s * ( np.exp(s*(0)) - 1 )
            print(f"error in time zero                                 : {x0_2.real}")

            x0_3 = speed_amplitude/s * ( np.exp(s*(t_small_sr)) - 1 )
            print(f"error in the end of simulation                     : {x0_3.real}")

            scenarios_dif_distance = speed_amplitude * t_small_sr
            print(f"distance distingishing right/wrong scenarions      : {scenarios_dif_distance}")

            error_adjusted = x0_3 - scenarios_dif_distance
            print(f"adjusted error is                                  : {error_adjusted.real}")

            relative_error = error_adjusted / scenarios_dif_distance
            print(f"relative error                                     : {relative_error.real}")

            calculated_relative_error = k_small_sr *  np.real(1/s * (np.exp(s*t_small_sr) - 1))  - 1 
            print(f"calculated relative error                          : {calculated_relative_error}")

            print("_"* 100)

        return k_small_sr *  np.real(1/s * (np.exp(s*t_small_sr) - 1))  - 1 


    def error_sr_de_sitter(s, print_data : bool = False):
        L_large_sr = 4 * l_y
        t_large_sr = L_large_sr / c
        k_large_sr = 1/t_large_sr 


        if print_data:
            V_large_sr = 100

            print("_"* 100)
            print(f"|||large distance sr experiment|||")

            print(f"L                                                  : {L_large_sr}")
            print(f"complex function                                   : {s}")
            print(f"speed of the moving source                         : {V_large_sr}")

            b = V_large_sr / c
            speed_amplitude = c * ( (1 - b**2)**0.5 - 1 ) + V_large_sr
            print(f"speed amplitude                                    : {speed_amplitude}")


            print(f"time of the simulation                             : {t_large_sr}")

            x0_2 = speed_amplitude/s * ( np.exp(s*(0)) - 1 )
            print(f"error in time zero                                 : {x0_2.real}")

            x0_3 = speed_amplitude/s * ( np.exp(s*(t_large_sr)) - 1 )
            print(f"error in the end of simulation                     : {x0_3.real}")

            scenarios_dif_distance = speed_amplitude * t_large_sr
            print(f"distance distingishing right/wrong scenarions      : {scenarios_dif_distance}")

            relative_error = x0_3 / scenarios_dif_distance
            print(f"relative error                                     : {relative_error.real}")

            calculated_relative_error = k_large_sr * np.real( 1/s * (np.exp(s*t_large_sr) - 1) )
            print(f"calculated relative error                          : {calculated_relative_error}")

            print("_"*100)


        return k_large_sr * np.real( 1/s * (np.exp(s*t_large_sr) - 1) )

    
    def error_gr_static_michelson_morley_positive_accel(s, print_data : bool = False):

        light_acceleration_positive = 100
        light_dv =  0
        L_gr_static_michelson_morley = 2

        t_gr_static_michelson_morley= L_gr_static_michelson_morley / c
        k_small_gr_positive = 2/(light_acceleration_positive*t_gr_static_michelson_morley**2)

        sigma = s.real
        omega = s.imag

        b = (sigma * light_dv - light_acceleration_positive) / omega
        X = complex(light_dv, b)

        mod_X = abs(X)
        phi = cmath.phase(X)          # arg(X) ∈ (-π, π]

        t0 = -phi / omega
        V_dif_small_gr  = mod_X * cmath.exp(sigma * t0)

        if print_data:
            print("_"*100)
            print(f"|||small distance positive acceleration gr experiment|||")

            print(f"L                                                  : {t_gr_static_michelson_morley}")
            print(f"V_dif_small_gr : {V_dif_small_gr.real}, t0 : {-t0}, s : {s}")

            V0_2 = V_dif_small_gr * np.exp(s*(-t0))
            print(f"Speed in t0 moment with new speed amplitude        : {V0_2.real}")

            a0_2 = V_dif_small_gr*s * np.exp(s*(-t0))
            print(f"Acceleration in t0 moment with new speed amplitude : {a0_2.real}")

            x0_2 = V_dif_small_gr/s * ( np.exp(s*(-t0)) - np.exp(s*(-t0) ) )
            print(f"Coordinate in t0 moment with new speed amplitude   : {x0_2.real}")

            dt = 1e-3
            x0_2_2 = V_dif_small_gr/s * ( np.exp(s*(dt + -t0)) - np.exp(s*(-t0) ) )
            print(f"Coordinate in t0+dt moment with new speed amplitude: {x0_2_2.real}")

            print(f"time of simulation is                              : {t_gr_static_michelson_morley}")

            V3 = V_dif_small_gr * ( np.exp(s*(t_gr_static_michelson_morley-t0))  ) 
            print(f"Speed in the end of the simulation                 : {V3.real}")

            x0_3 = V_dif_small_gr/s * ( np.exp(s*(t_gr_static_michelson_morley-t0)) - np.exp(s*(-t0) ) )
            print(f"Error in the end of the simulation                 : {x0_3.real}")

            scenarios_dif_distance = abs(light_acceleration_positive)/2 * t_gr_static_michelson_morley**2
            print(f"distance distingishing right/wrong scenarions      : {scenarios_dif_distance}")

            error_adjusted = x0_3 - scenarios_dif_distance
            print(f"adjusted error is                                  : {error_adjusted.real}")

            relative_error = error_adjusted / scenarios_dif_distance
            print(f"relative error                                     : {relative_error.real}")

            calculated_relative_error = k_small_gr_positive * np.real( (V_dif_small_gr/s)* ( np.exp(s*(t_gr_static_michelson_morley - t0)) - np.exp(s*(-t0)) ) )  - 1
            print(f"calculated relative error                          : {calculated_relative_error.real}")


            print("_"*100)


        return k_small_gr_positive * np.real( (V_dif_small_gr/s)* ( np.exp(s*(t_gr_static_michelson_morley - t0)) - np.exp(s*(-t0)) ) )  - 1
    

    def error_gr_static_michelson_morley_negative_accel(s, print_data : bool = False):
        light_acceleration_negative = -100
        light_dv = 0
        L_gr_static_michelson_morley = 2


        t_gr_static_michelson_morley= L_gr_static_michelson_morley / c
        k_small_gr_negative = 2/(-light_acceleration_negative*t_gr_static_michelson_morley**2)



        sigma = s.real
        omega = s.imag

        b = (sigma * light_dv - light_acceleration_negative) / omega
        X = complex(light_dv, b)

        mod_X = abs(X)
        phi = cmath.phase(X)          # arg(X) ∈ (-π, π]

        t0 = -phi / omega

        try:
            V_dif_small_gr  = mod_X * cmath.exp(sigma * t0)
        except OverflowError:
            print(f"Exception with {sigma, t0}")
            return 1000

        if print_data:
            print("_"*100)
            print(f"|||small distance negative acceleration gr experiment|||")

            print(f"L                                                  : {L_gr_static_michelson_morley}")
            print(f"V_dif_small_gr : {V_dif_small_gr.real}, t0 : {-t0}, s : {s}")

            V0_2 = V_dif_small_gr * np.exp(s*(-t0))
            print(f"Speed in t0 moment with new speed amplitude        : {V0_2.real}")

            a0_2 = V_dif_small_gr*s * np.exp(s*(-t0))
            print(f"Acceleration in t0 moment with new speed amplitude : {a0_2.real}")

            x0_2 = V_dif_small_gr/s * ( np.exp(s*(-t0)) - np.exp(s*(-t0) ) )
            print(f"Coordinate in t0 moment with new speed amplitude   : {x0_2.real}")

            dt = 1e-3
            x0_2_2 = V_dif_small_gr/s * ( np.exp(s*(dt + -t0)) - np.exp(s*(-t0) ) )
            print(f"Coordinate in t0+dt moment with new speed amplitude: {x0_2_2.real}")

            print(f"time of simulation is                              : {t_gr_static_michelson_morley}")

            V3 = V_dif_small_gr * ( np.exp(s*(t_gr_static_michelson_morley-t0))  ) 
            print(f"Speed in the end of the simulation                 : {V3.real}")


            x0_3 = V_dif_small_gr/s * ( np.exp(s*(t_gr_static_michelson_morley-t0)) - np.exp(s*(-t0) ) )
            print(f"Error in the end of the simulation                 : {x0_3.real}")

            scenarios_dif_distance = (-light_acceleration_negative)/2 * t_gr_static_michelson_morley**2
            print(f"distance distingishing right/wrong scenarions      : {scenarios_dif_distance}")

            error_adjusted = x0_3 + scenarios_dif_distance
            print(f"adjusted error is                                  : {error_adjusted.real}")

            relative_error = error_adjusted / scenarios_dif_distance
            print(f"relative error                                     : {relative_error.real}")

            calculated_relative_error = k_small_gr_negative * np.real( (V_dif_small_gr/s)* ( np.exp(s*(t_gr_static_michelson_morley - t0)) - np.exp(s*(-t0)) ) )  + 1
            print(f"calculated relative error                          : {calculated_relative_error.real}")


            print("_"*100)


        return k_small_gr_negative * np.real( (V_dif_small_gr/s)* ( np.exp(s*(t_gr_static_michelson_morley - t0)) - np.exp(s*(-t0)) ) )  + 1


    def error_gr_eddington_positive(s, print_data : bool = False):
        light_acceleration_positive = 100
        light_dv = 0

        L_large_gr = 30 * l_y / (365 * 24 * 60)
        t_large_gr = ( -c + (c**2 - 2 * light_acceleration_positive * L_large_gr)**0.5 ) / -light_acceleration_positive
        k_large_gr_positive = 2 /(light_acceleration_positive * t_large_gr**2)



        sigma = s.real
        omega = s.imag

        b = (sigma * light_dv - light_acceleration_positive) / omega
        X = complex(light_dv, b)

        mod_X = abs(X)
        phi = cmath.phase(X)          # arg(X) ∈ (-π, π]

        t0 = -phi / omega
        V_dif_large_gr  = mod_X * cmath.exp(sigma * t0)

        if print_data:
            print("_"*100)
            print(f"|||large distance [positive acceleration] gr experiment|||")

            print(f"L                                                  : {L_large_gr}")
            print(f"V_dif_large_gr : {V_dif_large_gr}, t0 : {-t0}, s : {s}")

            V0_2 = V_dif_large_gr * np.exp(s*(-t0))
            print(f"Speed in t0 moment with new speed amplitude        : {V0_2.real}")

            a0_2 = V_dif_large_gr*s * np.exp(s*(-t0))
            print(f"Acceleration in t0 moment with new speed amplitude : {a0_2.real}")

            x0_2 = V_dif_large_gr/s * ( np.exp(s*(-t0)) - np.exp(s*(-t0) ) )
            print(f"Coordinate in t0 moment with new speed amplitude   : {x0_2.real}")

            dt = 1e-3
            x0_2_2 = V_dif_large_gr/s * ( np.exp(s*(dt + -t0)) - np.exp(s*(-t0) ) )
            print(f"Coordinate in t0+dt moment with new speed amplitude: {x0_2_2.real}")


            print(f"time of simulation is                              : {t_large_gr}")

            x0_3 = V_dif_large_gr/s * ( np.exp(s*(t_large_gr-t0)) - np.exp(s*(-t0) ) )
            print(f"Error in the end of the simulation                 : {x0_3.real}")

            scenarios_dif_distance = light_acceleration_positive/2 * t_large_gr**2
            print(f"distance distingishing right/wrong scenarions      : {scenarios_dif_distance}")

            relative_error = x0_3 / scenarios_dif_distance
            print(f"relative error                                     : {relative_error.real}")

            calculated_relative_error = k_large_gr_positive   * np.real( V_dif_large_gr/s * ( np.exp( s*(t_large_gr - t0)) - np.exp(s*(-t0)) ) )
            print(f"calculated relative error                          : {calculated_relative_error.real}")


            print("_"*100)



        return k_large_gr_positive * np.real( V_dif_large_gr/s * ( np.exp( s*(t_large_gr - t0)) - np.exp(s*(-t0)) ) )


    def error_gr_eddington_negative(s, print_data : bool = False):

        light_acceleration_negative = -100
        L_large_gr = 30 * l_y / (365 * 24 * 60)
        t_large_gr = ( -c + (c**2 - 2 * light_acceleration_negative * L_large_gr)**0.5 ) / -light_acceleration_negative
        light_dv = 0

        k_large_gr_negative= 2 /(-light_acceleration_negative* t_large_gr**2)

        sigma = s.real
        omega = s.imag

        b = (sigma * light_dv - light_acceleration_negative) / omega
        X = complex(light_dv, b)

        mod_X = abs(X)
        phi = cmath.phase(X)          # arg(X) ∈ (-π, π]

        t0 = -phi / omega
        try:
            V_dif_large_gr  = mod_X * cmath.exp(sigma * t0)
        except OverflowError:
            print(f"Exception with {sigma, t0}")
            return 1000


        if print_data:
            print("_"*100)
            print(f"|||large distance [negative acceleration] gr experiment|||")

            print(f"L                                                  : {L_large_gr}")
            print(f"V_dif_large_gr : {V_dif_large_gr}, t0 : {-t0}, s : {s}")

            V0_2 = V_dif_large_gr * np.exp(s*(-t0))
            print(f"Speed in t0 moment with new speed amplitude        : {V0_2.real}")

            a0_2 = V_dif_large_gr*s * np.exp(s*(-t0))
            print(f"Acceleration in t0 moment with new speed amplitude : {a0_2.real}")

            x0_2 = V_dif_large_gr/s * ( np.exp(s*(-t0)) - np.exp(s*(-t0) ) )
            print(f"Coordinate in t0 moment with new speed amplitude   : {x0_2.real}")

            dt = 1e-3
            x0_2_2 = V_dif_large_gr/s * ( np.exp(s*(dt + -t0)) - np.exp(s*(-t0) ) )
            print(f"Coordinate in t0+dt moment with new speed amplitude: {x0_2_2.real}")


            print(f"time of simulation is                              : {t_large_gr}")

            x0_3 = V_dif_large_gr/s * ( np.exp(s*(t_large_gr-t0)) - np.exp(s*(-t0) ) )
            print(f"Error in the end of the simulation                 : {x0_3.real}")

            scenarios_dif_distance = -light_acceleration_negative/2 * t_large_gr**2
            print(f"distance distingishing right/wrong scenarions      : {scenarios_dif_distance}")

            relative_error = x0_3 / scenarios_dif_distance
            print(f"relative error                                     : {relative_error.real}")

            calculated_relative_error = k_large_gr_negative   * np.real( V_dif_large_gr/s * ( np.exp( s*(t_large_gr - t0)) - np.exp(s*(-t0)) ) )
            print(f"calculated relative error                          : {calculated_relative_error.real}")


            print("_"*100)



        return k_large_gr_negative * np.real( V_dif_large_gr/s * ( np.exp( s*(t_large_gr - t0)) - np.exp(s*(-t0)) ) )


        
    # ____________________________________________________________________________________________


    def objective(xy):
        s = complex(xy[0], xy[1])

        return  (
            error_sr_michelson_morley(s)**2 + 
            error_sr_de_sitter(s)**2 + 
            ((error_gr_static_michelson_morley_positive_accel(s)  +  error_gr_static_michelson_morley_negative_accel(s)) / 2)**2 +
            ((error_gr_eddington_positive(s)  +  error_gr_eddington_negative(s)) / 2)**2
            )
    
    res_de = differential_evolution(
        objective, [re_bounds, im_bounds],
        seed=42, popsize=30, mutation=0.7, recombination=0.9
    )

    res = minimize(
        objective, res_de.x,
        bounds=[re_bounds, im_bounds],
        method = "Nelder-Mead", tol=1e-14,
    )

    s_opt = complex(res.x[0], res.x[1])

    print(res)
    m, mu, k = get_coeffs(s_opt)

    print("-"*100)
    print(f"m, mu, k : {m, mu, k}")
    print(f"{m} * jerk = -{mu} * (light_acceleration - ether_acceleration) - {k} * (light_speed - ether_light_speed)")

    return (
        s_opt, 
        res.fun, 
        error_sr_michelson_morley(s_opt, print_data=True), 
        error_sr_de_sitter(s_opt, print_data=True), 
        (error_gr_static_michelson_morley_positive_accel(s_opt, print_data=True) + error_gr_static_michelson_morley_negative_accel(s_opt, print_data=True))/2,
        (error_gr_eddington_positive(s_opt, print_data=True) + error_gr_eddington_negative(s_opt, print_data=True))/2,
    )





def compare_simulations(s : complex, dv: float, da : float, simulation_time : float, dt : float = 1e-3):
    

    # initial values
    c = 3e8
    time = 0
    distance_traveled = 0
    current_speed = c + dv
    current_acceleration = da
    

    
    # getting equvalent Vdif, which gives the exact speed/acceleration in t = -t0
    Vdif, t0 = get_v_amp_t0_eqiv(s, dv, da)
    print(f"Vdif, t0 : {Vdif, -t0}")
    dv0 = Vdif     * np.exp(s*-t0)
    da0 = Vdif * s * np.exp(s*-t0)
    print(f"dv is {dv0.real} ({dv})")
    print(f"da is {da0.real} ({da})")

    # getting initial jerk out of prev data
    current_jerk = (Vdif * s**2 * np.exp(s*(- t0))).real

    print(f"    time       |distance_traveled|  error_distance |   current_speed     |    error_speed     |  current_acceleration  | error_acceleration |  current_jerk    |   error_jerk   ")

    # get coeffs for actual simulation
    m, mu, k = get_coeffs(s)

    while time < simulation_time + dt:

        #  Comparing simulation data and data given from the formula e**(s*t)
        def_distance = c * time
        d_distance = Vdif/s * (np.exp(s*(time - t0)) - np.exp(s*-t0))
        formula_distance = (def_distance + d_distance).real
        error_distance = distance_traveled - formula_distance

        formula_speed = c + (Vdif * np.exp(s*(time - t0))).real
        error_speed = current_speed - formula_speed

        formula_acceleration = (Vdif * s * np.exp(s*(time - t0))).real
        error_acceleration = current_acceleration - formula_acceleration

        formula_jerk = (Vdif * s**2 * np.exp(s*(time - t0))).real
        error_jerk = current_jerk - formula_jerk

        # printing data
        print(f"    {time:.2e}   |      {distance_traveled:.6e}   |     {error_distance:.2e}    |       {current_speed:.2e}      |     {error_speed:.2e}      |        {current_acceleration:.2e}        |      {error_acceleration:.2e}     |    {current_jerk:.2e}   |    {error_jerk:.2e}")

        # making another iteration
        current_jerk = (-mu * current_acceleration - k * (current_speed - c)) / m

        distance_traveled += current_speed * dt + current_acceleration/2 * dt**2 + current_jerk/6 * dt**3
        current_speed += current_acceleration*dt + current_jerk/2 * dt**2
        current_acceleration += current_jerk * dt

        # time increasing
        time += dt
        # tm.sleep(0.1)





if __name__ == "__main__":
    res  = find_optimal_s()


    print(res)

    m, mu, k = get_coeffs(res[0])
    print(f"m, mu, k : {m, mu, k}")


    # compare_simulations(
    #     s = res[0], 
    #     dv = 1e5, 
    #     da = 1e2, 
    #     simulation_time= 1e2, 
    #     dt = 1e-7,
    # )