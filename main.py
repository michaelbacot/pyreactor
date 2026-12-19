import numpy as np

from scipy.integrate import solve_ivp

import matplotlib.pyplot as plt

from constants import *
from logger import log_state

BETA = 0.0065       # delayed neutrom fraction
LAMBDA_GEN = 1.0e-5 # neutron generation time
LAM = 0.08          # precursor decay constant

def rho(t):
    if t < 0:
        return 0.0
    else:
        return 0.1 * BETA

n0 = 1.0
C0 = BETA * n0 / (LAMBDA_GEN * LAM)
y0 = [n0, C0]

def kinetics_rhs(t, y):
    n, C = y
    rho_t = rho(t)

    dn_dt = ((rho_t - BETA) / LAMBDA_GEN) * n + LAM * C
    dC_dt = (BETA / LAMBDA_GEN) * n - LAM * C

    return [dn_dt, dC_dt]


def main():
    print(C0)

    # print(f"Starting PyReactor with Pygame version {pygame.version.ver}")
    # pygame.init()
    #
    # clock = pygame.time.Clock()
    # dt = 0.0
    #
    # screen = pygame.display.set_mode((SCREEN_WIDTH, SCREEN_HEIGHT))
    #
    # while True:
    #     log_state()
    #     for event in pygame.event.get():
    #         if event.type == pygame.QUIT:
    #             return
    #     screen.fill("white")
    #     pygame.display.flip()
    #     dt = clock.tick(60) / 1000
    return


if __name__ == "__main__":
    main()
