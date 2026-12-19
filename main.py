import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

BETA = 0.0065       # delayed neutrom fraction
LAMBDA_GEN = 1.0e-5 # neutron generation time
LAM = 0.08          # precursor decay constant

def rho(t):
    if t < 1.0:
        return 0.0
    if t >= 1.0 and t < 5.0:
        return 0.5 * BETA
    else:
        return 0.0

def kinetics_rhs(t, y):
    n, C = y
    rho_t = rho(t)

    dn_dt = ((rho_t - BETA) / LAMBDA_GEN) * n + LAM * C
    dC_dt = (BETA / LAMBDA_GEN) * n - LAM * C

    return [dn_dt, dC_dt]

def main():
    #initial values for neutron and precusor pops
    n0 = 1.0
    C0 = BETA * n0 / (LAMBDA_GEN * LAM)
    y0 = [n0, C0]

    # verifying initial equalibirum, C ~8,000, dn = 0, dC = 0
    print(f"initial precursor population is {C0}")
    print(f"change in neutron pop is {kinetics_rhs(0, y0)[0]}")
    print(f"change in precursor pop is {kinetics_rhs(0, y0)[1]}")

    # integration solver
    sol = solve_ivp(
        kinetics_rhs,
        t_span=(0, 60),
        y0 = y0,
        method = "Radau",
        max_step = 0.01,
        rtol = 1e-8,
        atol=1e-10,
    )

    t = sol.t       # array of time points
    n = sol.y[0]    # first state power over time (neutrons)
    C = sol.y[1]    # second state variable over time  (precursors)

    plt.plot(t, n)
    plt.xlabel("Time (s)")
    plt.ylabel("Relative Power n")
    plt.grid(True)
    plt.show()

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
