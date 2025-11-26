""" Test the functions from project1.py. """
from project1 import number2base_rep, admissible, count_admissible, count_admissible_width, largest_multi_admissible

if number2base_rep(42, 2) != "101010": print("error in number2base_rep")
if admissible(256, 3) or not admissible(1202102012021, 10): 
    print("error in admissible")
if count_admissible(5, 1, 10**4) != 3153: print("error in count_admissible")
if count_admissible_width(3, 3) != 8 : print("error in count_admissible_width")
if largest_multi_admissible([3, 4], 1, 10**4) != 7880:
    print("error in largest_multi_admissible")
print("unittest completed.")
