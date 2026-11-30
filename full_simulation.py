# β Aurigae star system

from enum import Enum
import math
import time
import numpy as np
from scipy.integrate import tplquad
from scipy.special import hyp2f1

from pydantic import BaseModel


# !Variables for simulation

# light year in meters
l_y = 9.4607e+15

# parces
parsec = 3.08e16

# speed of 2 stars moving around the shared center of mass
ballistic_speed = 100e3

# speed of light
c = 3e8

# 1 ae distance, for logging a movement of photon
ae = 1.495979e+11

# mass of the star
sun_mass = 2e30

# radius of the star
sun_radius = 695500e3

# distance from star to the center of the masses
orbit_radius = 0.082 * ae / 2

# distance to earth from a center of the masses of 2 stars
# distance_to_earth = 81 * l_y
distance_to_earth = 1 * l_y

# full path star travel around the center of the mass
full_orbital_path = 2 * math.pi * orbit_radius

# time it takes a star to travel around center of the mass
full_orbit_time = full_orbital_path/ ballistic_speed

# radius of observable universe 
# observable_universe_r = 4.4*10e26
# # which part observable universe make of the whole
# observable_part = 0.01
# # diameter of the whole universe
# full_universe_r = observable_universe_r / observable_part
# # constant to transform 3d radius to 4d radius
# const_3d_4d_r = (2/(3*np.pi))**(1/3)
# # 4 dimensonal radius (distance to universe ancor mass)
# radius_4d = full_universe_r * const_3d_4d_r

# ! Variables representing "spring relationships" between light and local ether
# ! Described by formula 
# m * x'''(t) = - k * x'(t)  - mu * x''(t)

# from a s_value_optimization file
# m, mu, k : (1, 0.800228423892416, 0.9121221431696349)

# stiffness of string. Bigger - less jerk
m_string = 1

# resistance of string. Bigger - more jerk
k_string = 0.9121221431696349

# Dempher coef. More - less jerk
mu_string = 0.800228423892416



def get_speed_correction_coef(tip_speed : float, ancor_speed : float):
    """Ancor speed is a speed determined by r^n_ancor field, tip speed by r^3.737 field

n_ancor is undefined, so method shouldn't be used, or used with ancor_speed = 0
    
    """
    k = ( 1 + 2*ancor_speed/tip_speed * ((ancor_speed/tip_speed) - 1) )**0.5
    return k



def get_ballistic_speed_of_light(b : float, k : float = 1) -> float:
    """This method return ballistic speed of light from a moving object perspective
b - speed of light
k - Corrector coefficient for speed    
    
"""
    speed = c*(1 - (k * b/c)**2)**0.5
    return speed

def get_corrected_ballistic_speed_of_light(tip_speed : float, ancor_speed : float = 0):
    k = get_speed_correction_coef(tip_speed, ancor_speed)
    ballistic_speed = get_ballistic_speed_of_light(tip_speed, k)
    return ballistic_speed





def integrand(phi, theta, r, charge_density, force_coef, k, x_destination):
    """This method is an integral function, returning force of the filed to a random dot at distance r, of field desribed by 1/r**k
    
By the formula Filed = (charge/d**k) * cos(a), where a is an angle between normal vector of the sphere and vector between points
"""

    charge = r**2 * np.cos(theta) * charge_density * force_coef


    x = r * np.cos(phi) * np.cos(theta)
    y = r * np.sin(phi) * np.cos(theta)
    z = r * np.sin(theta)
    d = ((x_destination - x)**2 + y**2 + z**2)**0.5


    cosc = (1 -  (1 - (np.cos(phi) * np.cos(theta))**2 )/ ( (1 - x_destination/r)**2 - 2 * x_destination/r * (np.cos(phi) * np.cos(theta) - 1) ))**0.5
   
    field = (charge / d**k) * cosc

    return field




class Photon:
    """This class represent moving photon"""
    def __init__(self, x : float, y: float):
        # Saved starting speed of positions for logging purposes
        self.starting_position = x
        self.starting_speed : float = 0

        # photon coordinates
        self.x = x
        self.y = y
        

        # Photon speed in x direction (don't need y, since photon move in one direction)
        self.vx = 0.0

        # acceleraton and jerk
        self.ax = 0.0
        self.a2x = 0.0

    def tick(self, dt : float):

        self.x  += self.vx * dt + self.ax * dt**2 / 2 + self.a2x * dt**3 / 6
        self.vx += self.ax * dt + self.a2x * dt**2 / 2
        self.ax += self.a2x * dt
        



class AbstractMass:
    def __init__(self, radius : float, mass : float, name : str):
        self.radius = radius
        self.mass = mass
        self.name = name

    def get_calculated_field_force_with_correction_coef(self, distance : float, n):
        """Return strenght of the field and correction coefficient for shrinking mass"""
        calculated_coef = self.get_calculated_correction_coef(distance, n)
        real_field = self.get_force_point(distance, n) * calculated_coef
        return real_field, calculated_coef
    
    def get_force_point(self, distance : float, n):
        force_coef = 1
        vol = force_coef * self.mass / (distance**n)
        return vol
    
    def get_calculated_correction_coef(self, distance : float, n):
        z = (self.radius / distance) ** 2
        a = n / 2 - 1
        b = (n - 1) / 2
        term1 = hyp2f1(a, b, 2.5, z)
        term2 = hyp2f1(a + 1, b + 1, 3.5, z)
        return term1 + (n - 2) / 5 * z * term2
    





class MassElement(AbstractMass):
    def __init__(self, x: float, y: float, vx : float, vy : float, radius : float, mass : float, name : str):
        self.x = x
        self.y = y
        self.vx = vx
        self.vy = vy
        super().__init__(radius, mass, name)

        self.density = self.mass / (4/3 * np.pi * self.radius**3)


    def get_force_real(self, distance : float, n) -> float:
        force_coef = 1
        vol, abserror = tplquad(integrand, 0, self.radius,
            lambda r: -np.pi/2, lambda r: np.pi/2,
            lambda r, theta: 0, lambda r, theta: 2*np.pi,
            args=(self.density, force_coef, n, distance))
        
        return vol
    
    

    
    def get_field_force_and_shrinking_correction_coef(self, distance: float, n):
        field_from_point = self.get_force_point(distance, n)
        real_field = self.get_force_real(distance, n)
        experimental_coef = real_field/field_from_point

        calculated_coef = self.get_calculated_correction_coef(distance, n)

        return field_from_point, real_field, experimental_coef, calculated_coef
    

    


class CenterMass(MassElement):
    def __init__(self, x : float, y : float, mass : float, radius : float, name : str):
        super().__init__(x, y, 0, 0, radius, mass, name)






class Star(MassElement):
    def __init__(self, 
                angle : float, 
                angle_speed : float, 
                radius_rotation : float, 
                mass : float, 
                radius : float, 
                orbital_speed_around_galaxy_core : float,
                name : str, 
            ):
        self.angle = angle
        self.angle_speed = angle_speed
        self.radius_rotation = radius_rotation
        self.orbital_speed_around_galaxy_core = orbital_speed_around_galaxy_core
        self.name = name
        

        self.is_far_enough_to_consider_as_point = False

        super().__init__(
            x = self.radius_rotation * math.cos(self.angle), 
            y = self.radius_rotation * math.sin(self.angle),
            vx = self.radius_rotation * self.angle_speed  * math.sin(self.angle) + orbital_speed_around_galaxy_core,
            vy = self.radius_rotation * self.angle_speed  * math.cos(self.angle) + orbital_speed_around_galaxy_core,
            radius = radius,
            mass = mass,
            name=name
        )



        print(f"Star created. Coord {self.x}: {self.y}, speed x : {self.vx} : {self.vy}")
    
    @property
    def angle_in_grad(self):
        return self.angle * 180 / (2 * math.pi)


    def tick(self, dt : float):

        self.angle += self.angle_speed * dt
        self.x = self.radius_rotation * math.cos(self.angle) + self.orbital_speed_around_galaxy_core * dt
        self.y = self.radius_rotation * math.sin(self.angle)

        self.vx = self.radius_rotation * self.angle_speed * math.sin(self.angle) + self.orbital_speed_around_galaxy_core


        self.vy = self.radius_rotation * self.angle_speed * math.cos(self.angle)



    

    def test_rotation(self):
        starting_angle = self.angle - self.angle_speed
        for _ in range(1,300,1):
            self.tick()
            print(f"x : {self.x}, y : {self.y}, angle : {self.angle_in_grad}")

        self.angle = starting_angle
        self.tick()

    
    

class Scene:
    def __init__(self, stars: list[Star], center_mass: CenterMass, photon : Photon, simulated_distance : float):
        self.stars = stars
        self.photon = photon
        self.center_mass = center_mass
        
        self.dt_little = 1.0e-1
        self.dt_big = 10.0

        self.simulated_distance = simulated_distance
        self.time_passed = 0

        # fields by 1/r^n law, from field_n_optimization.py
        self.n = 3.737

        # calculate photon speed
        (
         ether_vx, 
         ether_vy, 
         full_ether_speed
        ) = self.calculate_ether_speed_in_dot()

        

        

        self.photon.vx = ether_vx + get_corrected_ballistic_speed_of_light(full_ether_speed)
        self.photon.starting_speed = self.photon.vx






    def get_distance_from_photon_to_star(self, star : MassElement ) -> float: 

        return ((self.photon.x - star.x)**2.0 + (self.photon.y - star.y)**2.0)**0.5
                


    def calculate_ether_speed_in_dot(self) -> tuple[float, float, float]: 

        # first element respresent x, sencond represent y
        upper_part = [0, 0]
        lower_part = [0, 0]

        for star in [self.center_mass] + self.stars:
            
            distance = self.get_distance_from_photon_to_star(star)
            real_field_other_method, _ = star.get_calculated_field_force_with_correction_coef(distance, self.n)

            upper_part[0] += star.vx * real_field_other_method
            upper_part[1] += star.vy * real_field_other_method


            lower_part[0] += real_field_other_method
            lower_part[1] += real_field_other_method




        ether_vx = upper_part[0]/lower_part[0]
        ether_vy = upper_part[1]/lower_part[1]
        full_ether_speed = (ether_vx**2 + ether_vy**2)**0.5


        return ether_vx, ether_vy, full_ether_speed
    
    def tick(self, dt: float):
        # get distance from photon

        scene_vx, scene_vy, full_scene_speed = self.calculate_ether_speed_in_dot()


        scene_speed_of_light = scene_vx + get_corrected_ballistic_speed_of_light(full_scene_speed)

        # m * x'''(t) = - k * x'(t)  - mu * x''(t)
        self.photon.a2x = (- k_string * (self.photon.vx - scene_speed_of_light) - mu_string * self.photon.ax) / m_string
        
        self.photon.tick(dt)
        for star in self.stars:
            star.tick(dt)

        return scene_speed_of_light



    def simulation(self,little_print_step : float = 0.1, big_print_step : float = 20):
        is_running = True
        number_of_ticks = 0

        print("Start simulation")


        # with FileManager('photon_path.txt', 'a') as f:


        while is_running:

            print_step = (
                little_print_step
                if any(not star.is_far_enough_to_consider_as_point for star in self.stars)
                else big_print_step
            )

            dt = (
                self.dt_little
                if any(not star.is_far_enough_to_consider_as_point for star in self.stars)
                else self.dt_big
            )

            scene_speed_of_light = self.tick(dt)


            number_of_ticks += 1
            self.time_passed += dt

            travelled_distance = self.photon.x - self.photon.starting_position
            path_to_travel = self.simulated_distance - self.photon.starting_position
            average_speed = travelled_distance / self.time_passed
            percentage_path = (travelled_distance*100)/path_to_travel

            text = f"""[Time : {self.time_passed:.2f} / Ticks : {number_of_ticks}] Jerk : {self.photon.a2x:.2e}, acc : {self.photon.ax:.2f}, speed : {self.photon.vx:.2f}, scene speed : {scene_speed_of_light:.2f}, travelled_distance : {travelled_distance:.2f} ({percentage_path:.3f}%) average_speed : {average_speed:.2f}\n"""
            print(text)
            # f.write(text)

            

            # if self.photon.x/ae > number_of_ae_passed + print_step:
            #     number_of_ae_passed += print_step

            #     travelled_distance = self.photon.x - self.photon.starting_position
            #     path_to_travel = self.simulated_distance - self.photon.starting_position
            #     average_speed = travelled_distance / self.time_passed
            #     print(f"Passed {number_of_ae_passed:.2f} ae. Time {self.time_passed:.8f} sec. Average speed : {average_speed} Distance {travelled_distance/(path_to_travel)* 100}%")


            if self.photon.x > self.simulated_distance:
                average_speed = (self.photon.x - self.photon.starting_position) / self.time_passed
                print(f"Finish simulation in {number_of_ticks:.2f} ticks with average speed {average_speed}, starting speed {self.photon.starting_speed}. Difference {average_speed/self.photon.starting_speed}")
                is_running = False

            # time.sleep(0.1)

            




def main_test():

    
    # center of the galaxy, represented as one giant black hole
    center_mass = CenterMass(
        x = 0, 
        y = 8e3 * parsec, 
        mass = 9e10 * sun_mass, 
        radius = 2.655e14, 
        name = "mass center galaxy"
    )

    angle_speed = ballistic_speed / orbit_radius

    aurigae_a = Star(
        angle = math.pi/2, 
        angle_speed = angle_speed, 
        radius_rotation = orbit_radius, 
        mass = 2.36 * sun_mass, 
        radius = 2.75 * sun_radius, 
        orbital_speed_around_galaxy_core = 10 * ballistic_speed,
        name = "aurigae_a"
    )
    aurigae_b = Star(
        angle = -math.pi/2, 
        angle_speed = angle_speed, 
        radius_rotation = orbit_radius,
        mass = 2.36 * sun_mass, 
        radius = 2.75 * sun_radius, 
        orbital_speed_around_galaxy_core = 10 * ballistic_speed,
        name = "aurigae_b"
    )

    starting_photon_position_x = aurigae_a.x + orbit_radius + 0.0001
    photon = Photon(starting_photon_position_x, aurigae_a.y)


    # finish_position = starting_photon_position + 300
    finish_position = distance_to_earth


    # little_print_step = 1e-8
    little_print_step = 10
    big_print_step = 100

    scene = Scene([aurigae_a, aurigae_b], center_mass, photon, finish_position)
    scene.simulation(little_print_step = little_print_step, big_print_step = big_print_step)








if __name__ == "__main__":
    main_test()

