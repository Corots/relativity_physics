from scipy.special import hyp2f1
import numpy as np
from scipy.integrate import tplquad
import time

def get_field_correction_coef(radius : float, distance : float, n):
    """This method resposibility is to calculate field correction coefficient, which allow you to squeeze mass to a single point and calculate its 1/distance^n field
Arguments:
radius - the radius of the object which generate field
distance - the distance from the point-sqeezed object to the point in which you are measuring field in
n - The power of the decaying of the field 1/distance^n

Return:
field_correction_coefficient - coefficient to calculate actual corrected field

The directions of the coefficient:
If distance/radius is a big number => coefficient always going to 1
If n = 2, coefficient is 1
If n > 2, coefficient > 1 => point-mass is bigger than its actually is
if n < 2, coefficient < 1 => point-mass is smaller than its actually is

Examples of values:
radius         |   distance         |    R/D    |     n     |     correction_coef
100000000.0    |   100000000.001    |    1.00   |     2     |    1.0000000
100000000.0    |   102000000.001    |    0.98   |     2     |    1.0000000
100000000.0    |   104000000.001    |    0.96   |     2     |    1.0000000
100000000.0    |   106000000.001    |    0.94   |     2     |    1.0000000
100000000.0    |   108000000.001    |    0.93   |     2     |    1.0000000
...
100000000.0    |   490000000.001    |    0.20   |     2     |    1.0000000
100000000.0    |   492000000.001    |    0.20   |     2     |    1.0000000
100000000.0    |   494000000.001    |    0.20   |     2     |    1.0000000
100000000.0    |   496000000.001    |    0.20   |     2     |    1.0000000
100000000.0    |   498000000.001    |    0.20   |     2     |    1.0000000

100000000.0    |   100000000.001    |    1.00   |     3     |    18.7661873
100000000.0    |   102000000.001    |    0.98   |     3     |    2.8215847
100000000.0    |   104000000.001    |    0.96   |     3     |    2.3807504
100000000.0    |   106000000.001    |    0.94   |     3     |    2.1422457
100000000.0    |   108000000.001    |    0.93   |     3     |    1.9838278
...
100000000.0    |   490000000.001    |    0.20   |     3     |    1.0171200
100000000.0    |   492000000.001    |    0.20   |     3     |    1.0169773
100000000.0    |   494000000.001    |    0.20   |     3     |    1.0168364
100000000.0    |   496000000.001    |    0.20   |     3     |    1.0166972
100000000.0    |   498000000.001    |    0.20   |     3     |    1.0165598

100000000.0    |   100000000.001    |    1.00   |     1     |    0.7500000
100000000.0    |   102000000.001    |    0.98   |     1     |    0.7637653
100000000.0    |   104000000.001    |    0.96   |     1     |    0.7758800
100000000.0    |   106000000.001    |    0.94   |     1     |    0.7867944
100000000.0    |   108000000.001    |    0.93   |     1     |    0.7967380
...
100000000.0    |   490000000.001    |    0.20   |     1     |    0.9916199
100000000.0    |   492000000.001    |    0.20   |     1     |    0.9916883
100000000.0    |   494000000.001    |    0.20   |     1     |    0.9917558
100000000.0    |   496000000.001    |    0.20   |     1     |    0.9918226
100000000.0    |   498000000.001    |    0.20   |     1     |    0.9918885

For a more examples run a show_examples_of_correction_coefficients method
    """
    z = (radius / distance) ** 2
    a = n / 2 - 1
    b = (n - 1) / 2
    term1 = hyp2f1(a, b, 2.5, z)
    term2 = hyp2f1(a + 1, b + 1, 3.5, z)
    return term1 + (n - 2) / 5 * z * term2


def show_examples_of_correction_coefficients():
    """This method is a more broad presentation of get_field_correction_coef method with different distance/radius/n configurations
Arguments : none
Return : none
"""

    radius = 100e6
    distance = radius
    radius_delta = 2e6
    number_of_steps = 200
    small_distance = 1e-3
    top_row_text = "radius         |   distance         |    R/D    |     n     |     correction_coef"

    # show the fact, what if n = 2, distance/radius doesn't matter and coefficient is always equal 1
    n = 2
    print(top_row_text)

    for i in range (0, number_of_steps, 1):
        temp_distance = distance + radius_delta * i + small_distance
        r_div_d = radius / temp_distance
        correction_coef = get_field_correction_coef(radius, temp_distance, n)

        print(f"{radius}    |   {temp_distance}    |    {r_div_d:.2f}   |     {n}     |    {correction_coef:.7f}")


    # show the fact what if n > 2, correction coefficient is > 1 and go to 1 if distance/radius growing
    n = 3
    print(f"\n\n")
    print(top_row_text)

    for i in range (0, number_of_steps, 1):
        temp_distance = distance + radius_delta * i + small_distance
        r_div_d = radius / temp_distance
        correction_coef = get_field_correction_coef(radius, temp_distance, n)

        print(f"{radius}    |   {temp_distance}    |    {r_div_d:.2f}   |     {n}     |    {correction_coef:.7f}")


    # show the face what if n < 2, correction coefficient is < 1 and go to 1 if distance/radius growing
    n = 1
    print(f"\n\n")
    print(top_row_text)

    for i in range (0, number_of_steps, 1):
        temp_distance = distance + radius_delta * i + small_distance
        r_div_d = radius / temp_distance
        correction_coef = get_field_correction_coef(radius, temp_distance, n)

        print(f"{radius}    |   {temp_distance}    |    {r_div_d:.2f}   |     {n}     |    {correction_coef:.7f}")




def integrand_field_in_the_dot(phi, theta, r, charge_density, field_coef, n, distance):
    """This method is an integral function, returning filed to a random dot at distance r, of field desribed by 1/r**n
    
By the formula Filed = (charge/d**k) * cos(a), where a is an angle between normal vector of the sphere and vector between points

Arguments:

integratable arguments:
phi - angle between x and z coordinates
theta - angle between x and y coordinates
r - radius of a sphere

constants:
charge_density - density of the charge. With constant charge within a sphere, if sphere is shrinked, densiry grows. If expand - it falls
field_coef - coefficient, which determening the field. For example, field_coef = G =  6.67e-11 for gravitational field
n - coefficient of field decay by 1/r**n . For "classical" fields (electromagnetic, gravitational), n = 2
distance - distance from a point mass to a point, in which we want to know a field

Return:
Actual calculated field for a non-point-like object

"""

    # charge = r**2 * np.cos(theta) * charge_density * field_coef

    minimal_volume = r**2 * np.cos(theta)
    charge = minimal_volume * charge_density * field_coef


    x = r * np.cos(phi) * np.cos(theta)
    y = r * np.sin(phi) * np.cos(theta)
    z = r * np.sin(theta)
    d = ((distance - x)**2 + y**2 + z**2)**0.5


    cosc = ( 1 - (1 - (np.cos(phi) * np.cos(theta))**2 ) / ( (1 - distance/r)**2 - 2 * distance/r * (np.cos(phi) * np.cos(theta) - 1) ) )**0.5
   
    field = (charge / d**n) * cosc

    return field


def get_field_integral_non_point(radius, distance, charge_density, field_coef, n):
    """This method using integrand_field_in_the_dot to integrate the field, generated by a charged sphere, so later we can use it to compare with a field, generated by a point, and calculate the difference
    
Arguments:
radius - radius of a sphere
distance - distance from a point mass to a point, in which we want to know a field
charge_density - density of the charge. With constant charge within a sphere, if sphere is shrinked, densiry grows. If expand - it falls
field_coef - coefficient, which determening the field. For example, field_coef = G =  6.67e-11 for gravitational field
n - coefficient of field decay by 1/r**n . For "classical" fields (electromagnetic, gravitational), n = 2


Return:
field_value - value field in the point
abserror - error due to the integration
    """

    

    field_value, abserror = tplquad(integrand_field_in_the_dot, 
                            0, radius,
                            lambda r: -np.pi/2, lambda r: np.pi/2,
                            lambda r, theta: 0, lambda r, theta: 2*np.pi,
                            args=(charge_density, field_coef, n, distance)
                            )
    
    return field_value, abserror




def get_field_point(charge : float, field_coef,  distance : float, n):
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


def get_field_correction_coefficient_by_integral_method():
    """This method goal is to calculate field correction coefficient by classical approach, by dividing field calculated by an integration, and point-like field
Method designed for printing the data, no input of output
    
Arguments : none
Return : none
   
"""
    radius = 100e6
    distance = radius
    radius_delta = 2e6
    number_of_steps = 200
    small_distance = 1e-3

    field_coef = 1e-5
    charge = 1e3
    charge_density = charge/ (4/3 * np.pi * radius**3)

    top_row_text = "radius         |   distance         |    R/D    |     n     |    corr_coef_i |   abs_error  | rel_error"

    # show the fact, what if n = 2, distance/radius doesn't matter and coefficient is always equal 1
    n = 2
    print(top_row_text)

    for i in range (0, number_of_steps, 1):
        temp_distance = distance + radius_delta * i + small_distance
        r_div_d = radius / temp_distance

        field_point = get_field_point(charge, field_coef, temp_distance, n)
        field_integration, abs_error = get_field_integral_non_point(radius, temp_distance, charge_density, field_coef, n)
        relative_error = abs_error/field_integration
        correction_coef = field_integration / field_point

        print(f"{radius}    |   {temp_distance}    |    {r_div_d:.2f}   |     {n}     |    {correction_coef:.7f}   |  {abs_error:.4e}  |  {relative_error:.4e}")


    # show the fact what if n > 2, correction coefficient is > 1 and go to 1 if distance/radius growing
    n = 3
    print(f"\n\n")
    print(top_row_text)

    for i in range (0, number_of_steps, 1):
        temp_distance = distance + radius_delta * i + small_distance
        r_div_d = radius / temp_distance

        field_point = get_field_point(charge, field_coef, temp_distance, n)
        field_integration, abs_error = get_field_integral_non_point(radius, temp_distance, charge_density, field_coef, n)
        relative_error = abs_error/field_integration
        correction_coef = field_integration / field_point

        print(f"{radius}    |   {temp_distance}    |    {r_div_d:.2f}   |     {n}     |    {correction_coef:.7f}   |  {abs_error:.4e}  |  {relative_error:.4e}")



    # show the fact what if n < 2, correction coefficient is < 1 and go to 1 if distance/radius growing
    n = 1
    print(f"\n\n")
    print(top_row_text)

    for i in range (0, number_of_steps, 1):
        temp_distance = distance + radius_delta * i + small_distance
        r_div_d = radius / temp_distance

        field_point = get_field_point(charge, field_coef, temp_distance, n)
        field_integration, abs_error = get_field_integral_non_point(radius, temp_distance, charge_density, field_coef, n)
        relative_error = abs_error/field_integration
        correction_coef = field_integration / field_point

        print(f"{radius}    |   {temp_distance}    |    {r_div_d:.2f}   |     {n}     |    {correction_coef:.7f}   |  {abs_error:.4e}  |  {relative_error:.4e}")





def full_print_compare_two_methods_of_getting_correction_coefficient():
    """print method, to compare two methods to get a field in certain point. By classical integral method and by correction coefficient

radius - radius of a sphere
distance - distance between center of a sphere and point to measure field
R/D - radius/distance
n - coefficient of field decay by 1/r**n . For "classical" fields (electromagnetic, gravitational), n = 2
corr_coef_i - correction coefficient calculated by integral method. Got it by dividing field found by integral with the field of the point-charge
abs_error - error from an integral method to get a field
relative_error - error from an integral method in relative term, relative to the field itself
correction_coef_f - correction coefficient found by the formula
correction_coeff_diff - difference in correction coefficient found by both methods : by formula and by integration
relative_correction_coeff_diff - correction_coeff_diff, but in relative term relative to correction_coef_f
integral_filed_time - time taken for integral method
formula_field_time - time taken using formula
"""
    radius = 100e6
    distance = radius
    radius_delta = 20e6
    number_of_steps = 600
    small_distance = 1e-3

    field_coef = 1e-5
    charge = 1e3
    charge_density = charge/ (4/3 * np.pi * radius**3)

    top_row_text = "radius         |   distance         |    R/D    |     n     |    corr_coef_i |   abs_error  | rel_error    | corr_coef_f | cor_cf_diff   |  rel_cor_cff_diff  | integral_coef_time  |  calc_coef_meth"


    # show the fact, what if n = 2, distance/radius doesn't matter and coefficient is always equal 1
    n = 2
    print(top_row_text)

    for i in range (0, number_of_steps, 1):
        temp_distance = distance + radius_delta * i + small_distance
        r_div_d = radius / temp_distance

        # using classical integral method to get a field
        current_time = time.time()
        field_integration, abs_error = get_field_integral_non_point(radius, temp_distance, charge_density, field_coef, n)
        integral_filed_time = time.time() - current_time

        # using formula to get corretion coeff and point field
        current_time = time.time()
        field_point = get_field_point(charge, field_coef, temp_distance, n)
        correction_coef_f = get_field_correction_coef(radius, temp_distance, n)
        real_field = field_point * correction_coef_f
        formula_field_time = time.time() - current_time

        relative_error = abs_error/field_integration
        correction_coef_i = field_integration / field_point


        correction_coeff_diff = correction_coef_f - correction_coef_i
        relative_correction_coeff_diff = correction_coeff_diff / correction_coef_f

        print(f"{radius}    |   {temp_distance}    |    {r_div_d:.2f}   |     {n}     |    {correction_coef_i:.7f}   |  {abs_error:.4e}  |  {relative_error:.4e}  |  {correction_coef_f:.7f}  |  {correction_coeff_diff:.7e}  |  {relative_correction_coeff_diff:.2e}  |  {integral_filed_time*1000:.3f}ms  |  {formula_field_time*1000:.3f}ms ")


    # show the fact what if n > 2, correction coefficient is > 1 and go to 1 if distance/radius growing
    n = 9.3
    print(f"\n\n")
    print(top_row_text)

    for i in range (0, number_of_steps, 1):
        temp_distance = distance + radius_delta * i + small_distance
        r_div_d = radius / temp_distance

        # using classical integral method to get a field
        current_time = time.time()
        field_integration, abs_error = get_field_integral_non_point(radius, temp_distance, charge_density, field_coef, n)
        integral_filed_time = time.time() - current_time

        # using formula to get corretion coeff and point field
        current_time = time.time()
        field_point = get_field_point(charge, field_coef, temp_distance, n)
        correction_coef_f = get_field_correction_coef(radius, temp_distance, n)
        real_field = field_point * correction_coef_f
        formula_field_time = time.time() - current_time


        relative_error = abs_error/field_integration
        correction_coef_i = field_integration / field_point


        correction_coeff_diff = correction_coef_f - correction_coef_i
        relative_correction_coeff_diff = correction_coeff_diff / correction_coef_f

        print(f"{radius}    |   {temp_distance}    |    {r_div_d:.2f}   |     {n}     |    {correction_coef_i:.7f}   |  {abs_error:.4e}  |  {relative_error:.4e}  |  {correction_coef_f:.7f}  |  {correction_coeff_diff:.7e}  |  {relative_correction_coeff_diff:.2e} |  {integral_filed_time*1000:.3f}ms  |  {formula_field_time*1000:.3f}ms ")


    # show the fact what if n < 2, correction coefficient is < 1 and go to 1 if distance/radius growing
    n = 1
    print(f"\n\n")
    print(top_row_text)

    for i in range (0, number_of_steps, 1):
        temp_distance = distance + radius_delta * i + small_distance
        r_div_d = radius / temp_distance

        # using classical integral method to get a field
        current_time = time.time()
        field_integration, abs_error = get_field_integral_non_point(radius, temp_distance, charge_density, field_coef, n)
        integral_filed_time = time.time() - current_time

        # using formula to get corretion coeff and point field
        current_time = time.time()
        field_point = get_field_point(charge, field_coef, temp_distance, n)
        correction_coef_f = get_field_correction_coef(radius, temp_distance, n)
        real_field = field_point * correction_coef_f
        formula_field_time = time.time() - current_time


        relative_error = abs_error/field_integration
        correction_coef_i = field_integration / field_point


        correction_coeff_diff = correction_coef_f - correction_coef_i
        relative_correction_coeff_diff = correction_coeff_diff / correction_coef_f

        print(f"{radius}    |   {temp_distance}    |    {r_div_d:.2f}   |     {n}     |    {correction_coef_i:.7f}   |  {abs_error:.4e}  |  {relative_error:.4e}  |  {correction_coef_f:.7f}  |  {correction_coeff_diff:.7e}  |  {relative_correction_coeff_diff:.2e} |  {integral_filed_time*1000:.3f}ms  |  {formula_field_time*1000:.3f}ms ")





if __name__ == "__main__":
    # calculate correction coefficient using formula
    # show_examples_of_correction_coefficients()

    # calculate correction coefficient directly from comparing integrated field and point field
    # get_field_correction_coefficient_by_integral_method()

    # full test : both methods to get a correction coefficients + relations + time difference of 2 methods
    full_print_compare_two_methods_of_getting_correction_coefficient()

