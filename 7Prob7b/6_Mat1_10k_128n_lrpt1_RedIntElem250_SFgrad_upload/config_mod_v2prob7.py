import numpy as np
# ------------------------------ network settings ---------------------------------------------------
iteration = 20
D_in = 2
H = 128
D_out = 2
lr = 0.1
# ------------------------------ material parameter -------------------------------------------------
model_energy = 'neohookeanV2'
ang_rot = np.pi/180*40.0
C10 = 0.16
D1 = 0.4
E = 450 # 598 # 450
nu = 0.125 #0.495# 0.125
param_c1 = 630
param_c2 = -1.2
param_c = 100
# ----------------------------- define structural parameters ---------------------------------------
filename = 'PostBucklingPosProb7Elem250.inp'
numGauss = 1
Length = 10.0
Height = 1.0
Depth = 1.0
known_left_ux = 0
known_left_uy = 0
bc_left_penalty = 1.0

known_right_tx = 0.0
known_right_ty = 0.0
bc_right_penalty = 1.0

known_left_tx = 0.0
known_left_ty = 0.0
bc_left_penalty = 1.0
# ------------------------------ define domain and collocation points -------------------------------
Nx = 153 # 120  # 120
Ny = 2 # 30  # 60
x_min, y_min = (0.0, 0.0)
hx = Length / (Nx - 1)
hy = Height / (Ny - 1)
shape = [Nx, Ny]
dxdy = [hx, hy]

# ------------------------------ data testing -------------------------------------------------------
num_test_x = 153
num_test_y = 2
