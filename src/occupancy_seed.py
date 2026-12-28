"""Compute the direct binary increment bounds for the price comparison."""
from fractions import Fraction
from math import ceil
from subprocess import check_output

TILT = Fraction(".59805")


def weights(depth):
    return [ceil(2**17 * (2*TILT)**i * (2-2*TILT)**(depth-i)) for i in range(depth+1)]


def generate(depth):
    data = " ".join(map(str, [depth, *weights(depth)]))
    return check_output(["build/occupancy_seed"], input=data, text=True)


if __name__ == "__main__":
    print(generate(26), end="")
