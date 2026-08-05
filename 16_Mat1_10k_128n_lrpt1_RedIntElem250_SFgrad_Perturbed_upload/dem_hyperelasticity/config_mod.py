import numpy as np
# ------------------------------ network settings ---------------------------------------------------
iteration = 20
D_in = 2
H = 32
D_out = 3
lr = 0.1
# ------------------------------ material parameter -------------------------------------------------
model_energy = 'PhaseFieldPlaneStrain2D'
E = 2.1E5 # 598 # 450
nu = 0.3 #0.495# 0.125
epsilon = 0.025
gamma = 0.0
yieldStress = 0.0
C10 = 0
D1 = 0
I = 0
A = 0
G = 0
kz = 0
param_c1 = 0
param_c2 = 0
param_c = 0
h = 0
# ----------------------------- define structural parameters ---------------------------------------
filename = 'MeshElem400.inp'
ang_rot = np.pi/180*40.0
numGauss = 2
Length = 1.0
Height = 1.0
Depth = 1.0
known_bottom_ux = 0.0
known_bottom_uy = 0.0
known_bottom_s = 0.0
known_left_ux = 0
known_left_uy = 0
bc_bottom_penalty = 100.0

known_top_ux = 0.0
known_top_uy = 1.0
known_top_s = 0.0
bc_top_penalty = 100.0


known_right_tx = 0.0
known_right_ty = -1.0
bc_right_penalty = 1.0

known_left_tx = 0.0
known_left_ty = 0.0
bc_left_penalty = 1.0
# ------------------------------ define domain and collocation points -------------------------------
Nx = 441 # 120  # 120
Ny = 1 # 30  # 60
x_min, y_min = (0.0, 0.0)
hx = Length / (Nx)
hy = Height / (Ny)
shape = [Nx, Ny]
dxdy = [hx, hy]

# ------------------------------ data testing -------------------------------------------------------
num_test_x = 441
num_test_y = 1
