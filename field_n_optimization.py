from decimal import Decimal
from scipy.special import hyp2f1
from scipy.optimize import differential_evolution, minimize


l_y = 9.4607e+15
parsec = 3.26 * l_y


star_radius = 6.957e8
star_mass = 1.99e30 

# center_black_hole_radius = 1e8
# center_black_hole_mass = 1.15e12 * star_mass
center_black_hole_radius = 3e14
center_black_hole_mass = 1.01e11 * star_mass
distance_from_black_hole_surface_to_star = 8e3 * parsec - center_black_hole_radius


part_of_distance_to_overcome_by_outside_field = 0.01

# on surface experiment
distance_above_surface = 100
equipment_lenght = 3
equipment_radius = 1
equipment_mass = 1


distance_to_another_star = 4*l_y

D_equal_removal = 100 * parsec





def get_correction_coef(radius : float, distance : float, n : float):
    """
Arguments:
radius - radius of the astronomical object
distance - distance from the center of the object to a point
n - law of field 1/d**n

return correction coefficient
    
    """
    z = (radius / distance) ** 2
    a = n / 2 - 1
    b = (n - 1) / 2
    term1 = hyp2f1(a, b, 2.5, z)
    term2 = hyp2f1(a + 1, b + 1, 3.5, z)
    return term1 + (n - 2) / 5 * z * term2


def get_field_point(charge : float, field_coef: float,  distance : float, n: float):
    """This method is for squzing a mass to a infinetly small point and calculating a field on a certain distance from this point

Arguments:
charge - full charge of the object. For example, mass for the gravitational field, electrical charge for electrical field
field_coef - coefficient, which determening the field. For example, field_coef = G =  6.67e-11 for gravitational field
distance - distance from a point mass to a point, in which we want to know a field
n - coefficient of field decay by 1/r**n . For "classical" fields (electromagnetic, gravitational), n = 2

Return:
calculated field to a point-like object

    """


    field = field_coef * charge / (distance**n)
    return field
    



def simulate():
    """
Situation 1: 
Infinetly close to an equipment. Field of equipment should overcome everything else

Situation 2:
Close to equipment, but the field of the star is overcome field of equipment and central black hole

Situation 3:
Far away from a star, but star is still overcome every over field

Situation 4:
Equal distance between star and center of the galaxy. Center of the galaxy field overcome

   
    """
    n = 1.0
    dn = 0.01
    n_final = 10

    V_equp = 400
    V_star = 200
    V_galaxy_center = 0


    n_current = n
    

    field_coef = 1e-10

    minimal_distance = 1e-5

    minimal_quadratic_errors_sum = None
    minimal_error_n = n

    

    print("    n     |     V_res_1    |    error_1     |   V_res_2     |    error_2   |   V_res_3     |    error_3    |     quadratic_errors_sum   ")

    while n_current <= n_final:
        
        # n_current = Decimal(n_current).normalize()

        quadratic_errors_sum = 0

        # __________________________________________________________________________
        # [1 situation] near the moving equipment

        # distance 1. From apparatus to a point
        d1_1 = equipment_radius + minimal_distance
        field_point_d1_1 = get_field_point(charge = equipment_mass, field_coef = field_coef, distance = d1_1, n = n_current)
        correction_coef_d1_1 = get_correction_coef(radius = equipment_radius, distance = d1_1, n = n_current)
        final_field_point_d1_1 = field_point_d1_1 * correction_coef_d1_1

        # distance 2. From a star center to a point
        d2_1 = star_radius + distance_above_surface
        field_point_d2_1 = get_field_point(charge = star_mass, field_coef = field_coef, distance = d2_1, n = n_current)
        correction_coef_d2_1 = get_correction_coef(radius=star_radius, distance=d2_1, n = n_current)
        final_field_point_d2_1 = field_point_d2_1 * correction_coef_d2_1


        # distance 3. From galaxy core to a point
        d3_1 = center_black_hole_radius + distance_from_black_hole_surface_to_star
        field_point_d3_1 = get_field_point(charge = center_black_hole_mass, field_coef = field_coef, distance = d3_1, n = n_current)
        correction_coef_d3_1 = get_correction_coef(radius=center_black_hole_radius, distance=d3_1, n = n_current)
        final_field_point_d3_1 = field_point_d3_1 * correction_coef_d3_1

        # finding resulting speed of ether and it's error relative to desired speed

        upper_part_1 = V_equp * final_field_point_d1_1 + V_star * final_field_point_d2_1 + V_galaxy_center * final_field_point_d3_1
        lower_part_1 = final_field_point_d1_1 + final_field_point_d2_1 + final_field_point_d3_1


        V_res_1 = upper_part_1/lower_part_1

        error_1 = V_equp - V_res_1
        quadratic_errors_sum += error_1**2

        # __________________________________________________________________________
        # [2 situation] moving object near the surface

        # distance 1. From apparatus to a point
        d1_2 = equipment_radius + part_of_distance_to_overcome_by_outside_field * equipment_lenght
        field_point_d1_2 = get_field_point(charge = equipment_mass, field_coef = field_coef, distance = d1_2, n = n_current)
        correction_coef_d1_2 = get_correction_coef(radius=equipment_radius, distance=d1_2, n = n_current)
        final_field_point_d1_2 = field_point_d1_2 * correction_coef_d1_2

        # distance 2. From a star center to a point
        d2_2 = star_radius + distance_above_surface
        field_point_d2_2 = get_field_point(charge = star_mass, field_coef = field_coef, distance = d2_2, n = n_current)
        correction_coef_d2_2 = get_correction_coef(radius=star_radius, distance=d2_2, n = n_current)
        final_field_point_d2_2 = field_point_d2_2 * correction_coef_d2_2

        # distance 3. From a galaxy center to a apparatus
        d3_2 = center_black_hole_radius + distance_from_black_hole_surface_to_star
        field_point_d3_2 = get_field_point(charge = center_black_hole_mass, field_coef = field_coef, distance = d3_2, n = n_current)
        correction_coef_d3_2 = get_correction_coef(radius=center_black_hole_radius, distance=d3_2, n = n_current)
        final_field_point_d3_2 = field_point_d3_2 * correction_coef_d3_2

        upper_part_2 = V_equp * final_field_point_d1_2 + V_star * final_field_point_d2_2 + V_galaxy_center * final_field_point_d3_2
        lower_part_2 = final_field_point_d1_2 + final_field_point_d2_2 + final_field_point_d3_2



        V_res_2 = upper_part_2/lower_part_2

        error_2 = V_star - V_res_2
        quadratic_errors_sum += error_2**2

        # __________________________________________________________________________
        # [3 situation] moving object not far away from star in astronomical sence


        # distance 1. From apparatus to a point
        d1_3 = star_radius + part_of_distance_to_overcome_by_outside_field * distance_to_another_star
        field_point_d1_3 = get_field_point(charge = equipment_mass, field_coef = field_coef, distance = d1_3, n = n_current)
        correction_coef_d1_3 = get_correction_coef(radius=equipment_radius, distance=d1_3, n = n_current)
        final_field_point_d1_3 = field_point_d1_3 * correction_coef_d1_3

        # distance 2. From a star center to a point
        d2_3 = star_radius + part_of_distance_to_overcome_by_outside_field * distance_to_another_star
        field_point_d2_3 = get_field_point(charge = star_mass, field_coef = field_coef, distance = d2_3, n = n_current)
        correction_coef_d2_3 = get_correction_coef(radius=star_radius, distance=d2_3, n = n_current)
        final_field_point_d2_3 = field_point_d2_3 * correction_coef_d2_3

        # distance 3. From a galaxy center to a apparatus
        d3_3 = center_black_hole_radius + distance_from_black_hole_surface_to_star
        field_point_d3_3 = get_field_point(charge = center_black_hole_mass, field_coef = field_coef, distance = d3_3, n = n_current)
        correction_coef_d3_3 = get_correction_coef(radius=center_black_hole_radius, distance=d3_3, n = n_current)
        final_field_point_d3_3 = field_point_d3_3 * correction_coef_d3_3

        # print(f"fields in 3 situation : {final_field_point_d3_3/final_field_point_d1_3, final_field_point_d3_3/final_field_point_d2_3}")
        upper_part_3 = V_equp * final_field_point_d1_3 + V_star * final_field_point_d2_3 + V_galaxy_center * final_field_point_d3_3
        lower_part_3 = final_field_point_d1_3 + final_field_point_d2_3 + final_field_point_d3_3

        V_res_3 = upper_part_3/lower_part_3
        error_3 = V_star - V_res_3

        quadratic_errors_sum += error_3**2

        # _____________________________________________________________
        # [4 situation] moving object as far away from a star as it's from the galactic core

        # distance 1. From apparatus to a point
        d1_4 = D_equal_removal
        field_point_d1_4 = get_field_point(charge = equipment_mass, field_coef = field_coef, distance = d1_4, n = n_current)
        correction_coef_d1_4 = get_correction_coef(radius=equipment_radius, distance=d1_4, n = n_current)
        final_field_point_d1_4 = field_point_d1_4 * correction_coef_d1_4

        # distance 2. From a star center to a point
        d2_4 = D_equal_removal
        field_point_d2_4 = get_field_point(charge = star_mass, field_coef = field_coef, distance = d2_4, n = n_current)
        correction_coef_d2_4 = get_correction_coef(radius=star_radius, distance=d2_4, n = n_current)
        final_field_point_d2_4 = field_point_d2_4 * correction_coef_d2_4

        # distance 3. From a galaxy center to a apparatus
        d3_4 = D_equal_removal
        field_point_d3_4 = get_field_point(charge = center_black_hole_mass, field_coef = field_coef, distance = d3_4, n = n_current)
        correction_coef_d3_4 = get_correction_coef(radius=center_black_hole_radius, distance=d3_4, n = n_current)
        final_field_point_d3_4 = field_point_d3_4 * correction_coef_d3_4

        upper_part_4 = V_equp * final_field_point_d1_4 + V_star * final_field_point_d2_4 + V_galaxy_center * final_field_point_d3_4
        lower_part_4 = final_field_point_d1_4 + final_field_point_d2_4 + final_field_point_d3_4

        V_res_4 = upper_part_4/lower_part_4
        error_4 = V_res_4 - V_galaxy_center

        quadratic_errors_sum += error_4**2




        quadratic_errors_sum = quadratic_errors_sum**0.5

        print(f"    {n_current:.2f}   |     {V_res_1:.2f}     |   {error_1:.2f}    |     {V_res_2:.2f}   |   {error_2:.2f}   |     {V_res_3:.2f}     |   {error_3:.2f}    |     {V_res_4:.2f}     |   {error_4:.2f}    |     {quadratic_errors_sum:.2f}   ")


        if not minimal_quadratic_errors_sum:
            minimal_quadratic_errors_sum = quadratic_errors_sum
            minimal_error_n = n_current

        elif quadratic_errors_sum < minimal_quadratic_errors_sum:
            minimal_quadratic_errors_sum = quadratic_errors_sum
            minimal_error_n = n_current

        n_current += dn


    print(f"minimal_error_n: {minimal_error_n} | minimal_quadratic_errors_sum : {minimal_quadratic_errors_sum}")

def test_correction_coef_specific_case():
    """Weird issue with correction coef goes from 8.27 to inf in 3 + 0.000000000000001 case. 
Issue resolve itself on 3 + 0.000000000000001e3 and 3 + 0.000000000000001e-1, probably inner libraly calculating error
Case doesn't affect final result, since its way far away from minimum
"""
    error_n = 3 + 0.000000000000001
    radius = 1
    distance = 1.00001
    correction_coef_d1_2 = get_correction_coef(radius=radius, distance=distance, n = error_n)
    print(correction_coef_d1_2)

    error_n_fixed_1 = 3 + 0.000000000000001e3
    correction_coef_d1_2_fixed_1 = get_correction_coef(radius=radius, distance=distance, n = error_n_fixed_1)
    print(correction_coef_d1_2_fixed_1)


def optimization_to_find_minimum_value(n_bounds=(2.0, 15.0)):


    V_equp = 400
    V_star = 200
    V_galaxy_center = 0

    

    field_coef = 1e-10

    minimal_distance = 1e-5



    def error_1(n):
        # [1 situation] near the moving equipment

        # distance 1. From apparatus to a point
        d1_1 = equipment_radius + minimal_distance
        field_point_d1_1 = get_field_point(charge = equipment_mass, field_coef = field_coef, distance = d1_1, n = n)
        correction_coef_d1_1 = get_correction_coef(radius = equipment_radius, distance = d1_1, n = n)
        final_field_point_d1_1 = field_point_d1_1 * correction_coef_d1_1

        # distance 2. From a star center to a point
        d2_1 = star_radius + distance_above_surface
        field_point_d2_1 = get_field_point(charge = star_mass, field_coef = field_coef, distance = d2_1, n = n)
        correction_coef_d2_1 = get_correction_coef(radius=star_radius, distance=d2_1, n = n)
        final_field_point_d2_1 = field_point_d2_1 * correction_coef_d2_1


        # distance 3. From galaxy core to a point
        d3_1 = center_black_hole_radius + distance_from_black_hole_surface_to_star
        field_point_d3_1 = get_field_point(charge = center_black_hole_mass, field_coef = field_coef, distance = d3_1, n = n)
        correction_coef_d3_1 = get_correction_coef(radius=center_black_hole_radius, distance=d3_1, n = n)
        final_field_point_d3_1 = field_point_d3_1 * correction_coef_d3_1

        # finding resulting speed of ether and it's error relative to desired speed

        upper_part_1 = V_equp * final_field_point_d1_1 + V_star * final_field_point_d2_1 + V_galaxy_center * final_field_point_d3_1
        lower_part_1 = final_field_point_d1_1 + final_field_point_d2_1 + final_field_point_d3_1


        V_res_1 = upper_part_1/lower_part_1

        error_1 = V_equp - V_res_1
        return error_1
    
    def error_2(n):
        # [2 situation] moving object near the surface

        # distance 1. From apparatus to a point
        d1_2 = equipment_radius + part_of_distance_to_overcome_by_outside_field * equipment_lenght
        field_point_d1_2 = get_field_point(charge = equipment_mass, field_coef = field_coef, distance = d1_2, n = n)
        correction_coef_d1_2 = get_correction_coef(radius=equipment_radius, distance=d1_2, n = n)
        final_field_point_d1_2 = field_point_d1_2 * correction_coef_d1_2

        # distance 2. From a star center to a point
        d2_2 = star_radius + distance_above_surface
        field_point_d2_2 = get_field_point(charge = star_mass, field_coef = field_coef, distance = d2_2, n = n)
        correction_coef_d2_2 = get_correction_coef(radius=star_radius, distance=d2_2, n = n)
        final_field_point_d2_2 = field_point_d2_2 * correction_coef_d2_2

        # distance 3. From a galaxy center to a apparatus
        d3_2 = center_black_hole_radius + distance_from_black_hole_surface_to_star
        field_point_d3_2 = get_field_point(charge = center_black_hole_mass, field_coef = field_coef, distance = d3_2, n = n)
        correction_coef_d3_2 = get_correction_coef(radius=center_black_hole_radius, distance=d3_2, n = n)
        final_field_point_d3_2 = field_point_d3_2 * correction_coef_d3_2

        upper_part_2 = V_equp * final_field_point_d1_2 + V_star * final_field_point_d2_2 + V_galaxy_center * final_field_point_d3_2
        lower_part_2 = final_field_point_d1_2 + final_field_point_d2_2 + final_field_point_d3_2



        V_res_2 = upper_part_2/lower_part_2

        error_2 = V_star - V_res_2
        return error_2
    

    def error_3(n):
        # [3 situation] moving object not far away from star in astronomical sence


        # distance 1. From apparatus to a point
        d1_3 = star_radius + part_of_distance_to_overcome_by_outside_field * distance_to_another_star
        field_point_d1_3 = get_field_point(charge = equipment_mass, field_coef = field_coef, distance = d1_3, n = n)
        correction_coef_d1_3 = get_correction_coef(radius=equipment_radius, distance=d1_3, n = n)
        final_field_point_d1_3 = field_point_d1_3 * correction_coef_d1_3

        # distance 2. From a star center to a point
        d2_3 = star_radius + part_of_distance_to_overcome_by_outside_field * distance_to_another_star
        field_point_d2_3 = get_field_point(charge = star_mass, field_coef = field_coef, distance = d2_3, n = n)
        correction_coef_d2_3 = get_correction_coef(radius=star_radius, distance=d2_3, n = n)
        final_field_point_d2_3 = field_point_d2_3 * correction_coef_d2_3

        # distance 3. From a galaxy center to a apparatus
        d3_3 = center_black_hole_radius + distance_from_black_hole_surface_to_star
        field_point_d3_3 = get_field_point(charge = center_black_hole_mass, field_coef = field_coef, distance = d3_3, n = n)
        correction_coef_d3_3 = get_correction_coef(radius=center_black_hole_radius, distance=d3_3, n = n)
        final_field_point_d3_3 = field_point_d3_3 * correction_coef_d3_3

        upper_part_3 = V_equp * final_field_point_d1_3 + V_star * final_field_point_d2_3 + V_galaxy_center * final_field_point_d3_3
        lower_part_3 = final_field_point_d1_3 + final_field_point_d2_3 + final_field_point_d3_3

        V_res_3 = upper_part_3/lower_part_3
        error_3 = V_star - V_res_3

        return error_3
    
    def error_4(n):
        # [4 situation] moving object as far away from a star as it's from the galactic core

        # distance 1. From apparatus to a point
        d1_4 = D_equal_removal
        field_point_d1_4 = get_field_point(charge = equipment_mass, field_coef = field_coef, distance = d1_4, n = n)
        correction_coef_d1_4 = get_correction_coef(radius=equipment_radius, distance=d1_4, n = n)
        final_field_point_d1_4 = field_point_d1_4 * correction_coef_d1_4

        # distance 2. From a star center to a point
        d2_4 = D_equal_removal
        field_point_d2_4 = get_field_point(charge = star_mass, field_coef = field_coef, distance = d2_4, n = n)
        correction_coef_d2_4 = get_correction_coef(radius=star_radius, distance=d2_4, n = n)
        final_field_point_d2_4 = field_point_d2_4 * correction_coef_d2_4

        # distance 3. From a galaxy center to a apparatus
        d3_4 = D_equal_removal
        field_point_d3_4 = get_field_point(charge = center_black_hole_mass, field_coef = field_coef, distance = d3_4, n = n)
        correction_coef_d3_4 = get_correction_coef(radius=center_black_hole_radius, distance=d3_4, n = n)
        final_field_point_d3_4 = field_point_d3_4 * correction_coef_d3_4

        upper_part_4 = V_equp * final_field_point_d1_4 + V_star * final_field_point_d2_4 + V_galaxy_center * final_field_point_d3_4
        lower_part_4 = final_field_point_d1_4 + final_field_point_d2_4 + final_field_point_d3_4

        V_res_4 = upper_part_4/lower_part_4
        error_4 = V_res_4 - V_galaxy_center

        return error_4



    

    def objective(n):
        return (error_1(n)**2 + error_2(n)**2  + error_3(n)**2 + error_4(n)**2 )**0.5
    
    res_de = differential_evolution(
        objective, [n_bounds],
        seed=42, popsize=30, mutation=0.7, recombination=0.9
    )

    res = minimize(
        objective, res_de.x,
        bounds=[n_bounds],
        tol=1e-14
    )

    n_opt = res.x[0]

    return res, res.fun, error_1(n_opt), error_2(n_opt), error_3(n_opt), error_4(n_opt)



if __name__ == "__main__":
    # simulate()

    (
        res, 
        res_fun, 
        error_1, 
        error_2, 
        error_3, 
        error_4
    ) = optimization_to_find_minimum_value()
    
    print(
        res, 
        res_fun, 
        error_1, 
        error_2, 
        error_3, 
        error_4
    )
    
    # print(test_correction_coef_specific_case())
