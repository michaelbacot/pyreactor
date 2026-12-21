import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

BETA = 0.0065       # delayed neutrom fraction
LAMBDA_GEN = 1.0e-5 # neutron generation time
LAM = 0.08          # precursor decay constant

P0 = 3000.0         # steady state 100% power
TF0 = 600.0         # steady state feul temp
TC0 = 300.0         # steady state cold leg temp
TS = 270.0          # steady state steam temp
MCP_F = 27.0        # feul heat capacity
MCP_C = 1400.0      # coolant heat capacity
ALPHA_F = -3.0e-5   # feul reactivity temp coefficient (dopplar)
ALPHA_M = -2.0e-4   # moderator reactivity temp coefficient

UA_FC = P0 / (TF0 - TC0)
UA_S = P0 / (TC0 - TS)

def rho(t):
    if t < 1.0:
        return 0.0
    else:
        return 0.1 * BETA

def plant_rhs(t, y):
    n, C, Tf, Tc = y

    rho_total = rho(t) + ALPHA_F * (Tf - TF0) + ALPHA_M * (Tc - TC0)

    dn_dt = ((rho_total - BETA) / LAMBDA_GEN) * n + LAM * C
    dC_dt = (BETA / LAMBDA_GEN) * n - LAM * C
    dTf_dt = (P0 * n - UA_FC * (Tf - Tc)) / MCP_F
    dTc_dt = (UA_FC * (Tf - Tc) - UA_S * (Tc - TS)) / MCP_C

    return [dn_dt, dC_dt, dTf_dt, dTc_dt]

def main():
    #initial values for neutron and precusor pops
    n0 = 1.0
    C0 = BETA * n0 / (LAMBDA_GEN * LAM)
    y0 = [n0, C0, TF0, TC0]

    # verifying initial equalibirum, C ~8,000, dn = 0, dC = 0
    print(f"initial precursor population is {C0}")
    print(plant_rhs(0, y0))

    # integration solver
    sol = solve_ivp(
        plant_rhs,
        t_span=(0, 200),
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
