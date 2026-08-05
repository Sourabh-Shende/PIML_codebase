from dem_hyperelasticity.config import *
# from config_mod import *
from vertexfrminp import*
from gaussintegrationpoints import*

class EnergyModel:
    # ---------------------------------------------------------------------------------------------------------------------------
    def __init__(self, energy, dim, E=None, nu=None, C10=None, D1=None, I=None, A=None, G=None, kz=None, param_c1=None, param_c2=None, param_c=None,h = None,epsilon = None, gamma= None, yieldStress= None):
    # def __init__(self, energy, dim, C10=None, D1=None, param_c1=None, param_c2=None, param_c=None):
        self.type = energy
        self.dim = dim
        if self.type == 'neohookean':
            self.mu = E / (2 * (1 + nu))
            self.lam = (E * nu) / ((1 + nu) * (1 - 2 * nu))
            # self.C10 = C10
            # self.D1 = D1
        if self.type == 'neohookeanV2':
            self.C10 = C10
            self.D1 = D1
        
        if self.type == 'neohookeanV2SRI':
            self.C10 = C10
            self.D1 = D1
        
        
        if self.type == 'neohookeanV3':
            self.C10 = C10
            self.D1 = D1
        
        if self.type == 'neohookeanV4':
            self.C10 = C10
            self.D1 = D1
        
        if self.type == 'neohookeanV5':
            self.C10 = C10
            self.D1 = D1
            
        if self.type == 'mooneyrivlin':
            self.param_c1 = param_c1
            self.param_c2 = param_c2
            self.param_c = param_c
            self.param_d = 2 * (self.param_c1 + 2 * self.param_c2)
            
        if self.type == 'LinearElasticityPlaneStress':        
            self.E = E
            self.nu = nu
            self.c11 = E/(1-nu**2)
            self.c22 = E/(1-nu**2)
            self.c12 = E*nu/(1-nu**2)
            self.c21 = E*nu/(1-nu**2)
            self.c31 = 0.0
            self.c32 = 0.0
            self.c13 = 0.0
            self.c23 = 0.0
            self.c33 = E/(2*(1+nu))
            
        if self.type == 'LinearElasticityPlaneStrain':
            self.E = E
            self.nu = nu
            self.c11 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c22 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c12 = E*nu/((1-2*nu)*(1+nu))
            self.c21 = E*nu/((1-2*nu)*(1+nu))
            self.c31 = 0.0
            self.c32 = 0.0
            self.c13 = 0.0
            self.c23 = 0.0
            self.c33 = E/(2*(1+nu))
            
        if self.type == 'LinearElas5ticityPlaneStrainPolar':
            self.E = E
            self.nu = nu
            self.c11 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c22 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c12 = E*nu/((1-2*nu)*(1+nu))
            self.c21 = E*nu/((1-2*nu)*(1+nu))
            self.c31 = 0.0
            self.c32 = 0.0
            self.c13 = 0.0
            self.c23 = 0.0
            self.c33 = E/(1+nu)
        
        if self.type == 'Solid3D':        
            self.E = E
            self.nu = nu
            
            self.c11 = E *(1-nu)/((1+nu)*(1-2*nu))
            self.c22 = E *(1-nu)/((1+nu)*(1-2*nu))
            self.c33 = E *(1-nu)/((1+nu)*(1-2*nu))
            self.c12 = E*nu/((1+nu)*(1-2*nu))
            self.c13 = E*nu/((1+nu)*(1-2*nu))
            self.c21 = E*nu/((1+nu)*(1-2*nu))
            self.c23 = E*nu/((1+nu)*(1-2*nu))
            self.c31 = E*nu/((1+nu)*(1-2*nu))
            self.c32 = E*nu/((1+nu)*(1-2*nu))
            self.c44 = E/(2*(1+nu))
            self.c55 = E/(2*(1+nu))
            self.c66 = E/(2*(1+nu))
            
            
            
        if self.type == 'EulerBernoulli1D' or self.type == 'EulerBernoulli2dof1D':
            self.E = E
            self.I = I
        
        if self.type == 'Timoshenko1D':
            self.E = E
            self.I = I
            self.G = G 
            self.A = A
            self.kz = kz
        

        if self.type == 'CPT':
            self.E = E
            self.nu = nu
            self.h = h
        
        if self.type == 'MPT':
            self.E = E
            self.nu = nu
            self.h = h
            self.kz = kz
        
        if self.type == 'PhaseFieldPlaneStrain2D':
            self.E = E
            self.nu = nu
            self.lamda = E*nu/((1-2*nu)*(1+nu))
            self.mu = E/(2*(1+nu))
            self.c11 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c22 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c12 = E*nu/((1-2*nu)*(1+nu))
            self.c21 = E*nu/((1-2*nu)*(1+nu))
            self.c31 = 0.0
            self.c32 = 0.0
            self.c13 = 0.0
            self.c23 = 0.0
            self.c33 = E/(2*(1+nu))
            self.epsilon = epsilon
            self.gamma = gamma
            self.yieldStress = yieldStress
        
        
        if self.type == 'PhaseFieldPlaneStrain2DSFGrad':
            self.E = E
            self.nu = nu
            self.lamda = E*nu/((1-2*nu)*(1+nu))
            self.mu = E/(2*(1+nu))
            self.c11 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c22 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c12 = E*nu/((1-2*nu)*(1+nu))
            self.c21 = E*nu/((1-2*nu)*(1+nu))
            self.c31 = 0.0
            self.c32 = 0.0
            self.c13 = 0.0
            self.c23 = 0.0
            self.c33 = E/(2*(1+nu))
            self.epsilon = epsilon
            self.gamma = gamma
            self.yieldStress = yieldStress
        
        
        
        if self.type == 'PhaseFieldPlaneStrainBulkUnpin2D':
            self.E = E
            self.nu = nu
            self.lamda = E*nu/((1-2*nu)*(1+nu))
            self.mu = E/(2*(1+nu))
            self.c11 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c22 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c12 = E*nu/((1-2*nu)*(1+nu))
            self.c21 = E*nu/((1-2*nu)*(1+nu))
            self.c31 = 0.0
            self.c32 = 0.0
            self.c13 = 0.0
            self.c23 = 0.0
            self.c33 = E/(2*(1+nu))
            self.epsilon = epsilon
            self.gamma = gamma
            self.yieldStress = yieldStress
            
        if self.type == 'PhaseFieldPlaneStrainBulk2D':
            self.E = E
            self.nu = nu
            self.lamda = E*nu/((1-2*nu)*(1+nu))
            self.mu = E/(2*(1+nu))
            self.c11 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c22 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c12 = E*nu/((1-2*nu)*(1+nu))
            self.c21 = E*nu/((1-2*nu)*(1+nu))
            self.c31 = 0.0
            self.c32 = 0.0
            self.c13 = 0.0
            self.c23 = 0.0
            self.c33 = E/(2*(1+nu))
            self.epsilon = epsilon
            self.gamma = gamma
            self.yieldStress = yieldStress
        
        if self.type == 'PhaseFieldPlaneStrainBulk2DMod':
            self.E = E
            self.nu = nu
            self.lamda = E*nu/((1-2*nu)*(1+nu))
            self.mu = E/(2*(1+nu))
            self.c11 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c22 = E*(1-nu)/((1-2*nu)*(1+nu))
            self.c12 = E*nu/((1-2*nu)*(1+nu))
            self.c21 = E*nu/((1-2*nu)*(1+nu))
            self.c31 = 0.0
            self.c32 = 0.0
            self.c13 = 0.0
            self.c23 = 0.0
            self.c33 = E/(2*(1+nu))
            self.epsilon = epsilon
            self.gamma = gamma
            self.yieldStress = yieldStress
            
    def getSlope(self, u, x):
        if self.type == 'EulerBernoulli1D' or self.type == 'EulerBernoulli2dof1D':
            if self.dim == 1:
                return self.EulerBernoulli1D(u, x)[1]
                
    
                
    def getStoredEnergy(self, u, x,u_grad=None, uv=None, xv=None, F11_old=None, F12_old=None, F21_old=None, F22_old=None):
        if self.type == 'neohookean':
            if self.dim == 2:
                return self.NeoHookean2D(u, x)
            if self.dim == 3:
                return self.NeoHookean3D(u, x)
        if self.type == 'neohookeanV2':
            if self.dim == 2:
                return self.NeoHookeanV22D(u, x)
            if self.dim == 3:
                return self.NeoHookeanV23D(u, x)
        if self.type == 'neohookeanV2SRI':
            if self.dim == 2:
                return self.NeoHookeanV2SRI2D(u, x, uv, xv)
            if self.dim == 3:
                return self.NeoHookeanV23D(u, x)
        if self.type == 'neohookeanV3':
            if self.dim == 2:
                return self.NeoHookeanV32D(u, x)
            if self.dim == 3:
                return self.NeoHookeanV23D(u, x)
        if self.type == 'neohookeanV4':
            if self.dim == 2:
                return self.NeoHookeanV42D(u, x)
            if self.dim == 3:
                return self.NeoHookeanV23D(u, x)
        if self.type == 'neohookeanV5':
            if self.dim == 2:
                return self.NeoHookeanV52D(u, x,F11_old, F12_old, F21_old, F22_old)
            if self.dim == 3:
                return self.NeoHookeanV23D(u, x)

                
        if self.type == 'mooneyrivlin':
            if self.dim == 2:
                return self.MooneyRivlin2D(u, x)
            if self.dim == 3:
                return self.MooneyRivlin3D(u, x)
                
        if self.type == 'LinearElasticityPlaneStress':
            if self.dim == 2:
                return self.LinearElasticityPlaneStress2D(u, x)
                
        
                
        if self.type == 'LinearElasticityPlaneStrain':
            if self.dim == 2:
                return self.LinearElasticityPlaneStrain2D(u, x)
        
        
            
        if self.type == 'LinearElasticityPlaneStrainPolar':
            if self.dim == 2:
                return self.LinearElasticityPlaneStrainPolar2D(u, x)
                
        if self.type == 'Solid3D':
           if self.dim == 3:
                return self.Solid3D(u, x)
        
        if self.type == 'EulerBernoulli1D' or self.type == 'EulerBernoulli2dof1D':
            if self.dim == 1:
                return self.EulerBernoulli1D(u, x)[0]
        
        if self.type == 'Timoshenko1D':
            if self.dim == 1:
                return self.Timoshenko1D(u, x)
                
        if self.type == 'CPT':
            if self.dim == 2:
                return self.CPT2D(u, x)
        
        if self.type == 'MPT':
            if self.dim == 2:
                return self.MPT2D(u, x)
        
        
        if self.type == 'PhaseFieldPlaneStrain2D':
            if self.dim == 2:
                return self.PhaseFieldPlaneStrain2D(u, x)
        
        if self.type == 'PhaseFieldPlaneStrain2DSFGrad':
            if self.dim == 2:
                return self.PhaseFieldPlaneStrain2DSFGrad(u, x, u_grad)
                
        
        if self.type == 'PhaseFieldPlaneStrainBulkUnpin2D':
            if self.dim == 2:
                return self.PhaseFieldPlaneStrainBulkUnpin2D(u, x)
        
        if self.type == 'PhaseFieldPlaneStrainBulk2D':
            if self.dim == 2:
                return self.PhaseFieldPlaneStrainBulk2D(u, x)
        
        if self.type == 'PhaseFieldPlaneStrainBulk2DMod':
            if self.dim == 2:
                return self.PhaseFieldPlaneStrainBulk2DMod(u, x)
        
        if self.type == 'area2D':
            if self.dim == 2:
                return self.area2D(u, x)
        
    def MooneyRivlin3D(self, u, x):
        duxdxyz = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxyz = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duzdxyz = grad(u[:, 2].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        Fxx = duxdxyz[:, 0].unsqueeze(1) + 1
        Fxy = duxdxyz[:, 1].unsqueeze(1) + 0
        Fxz = duxdxyz[:, 2].unsqueeze(1) + 0
        Fyx = duydxyz[:, 0].unsqueeze(1) + 0
        Fyy = duydxyz[:, 1].unsqueeze(1) + 1
        Fyz = duydxyz[:, 2].unsqueeze(1) + 0
        Fzx = duzdxyz[:, 0].unsqueeze(1) + 0
        Fzy = duzdxyz[:, 1].unsqueeze(1) + 0
        Fzz = duzdxyz[:, 2].unsqueeze(1) + 1
        detF = Fxx * (Fyy * Fzz - Fyz * Fzy) - Fxy * (Fyx * Fzz - Fyz * Fzx) + Fxz * (Fyx * Fzy - Fyy * Fzx)
        C11 = Fxx ** 2 + Fyx ** 2 + Fzx ** 2
        C12 = Fxx * Fxy + Fyx * Fyy + Fzx * Fzy
        C13 = Fxx * Fxz + Fyx * Fyz + Fzx * Fzz
        C21 = Fxy * Fxx + Fyy * Fyx + Fzy * Fzx
        C22 = Fxy ** 2 + Fyy ** 2 + Fzy ** 2
        C23 = Fxy * Fxz + Fyy * Fyz + Fzy * Fzz
        C31 = Fxz * Fxx + Fyz * Fyx + Fzz * Fzx
        C32 = Fxz * Fxy + Fyz * Fyy + Fzz * Fzy
        C33 = Fxz ** 2 + Fyz ** 2 + Fzz ** 2
        trC = C11 + C22 + C33
        trC2 = C11*C11 + C12*C21 + C13*C31 + C21*C12 + C22*C22 + C23*C32 + C31*C13 + C32*C23 + C33*C33
        I1 = trC
        I2 = 0.5 * (trC*trC - trC2)
        J = detF
        strainEnergy = self.param_c * (J - 1) ** 2 - self.param_d * torch.log(J) + self.param_c1 * (
                I1 - 3) + self.param_c2 * (I2 - 3)
        return strainEnergy


    def MooneyRivlin2D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        Fxx = duxdxy[:, 0].unsqueeze(1) + 1
        Fxy = duxdxy[:, 1].unsqueeze(1) + 0
        Fyx = duydxy[:, 0].unsqueeze(1) + 0
        Fyy = duydxy[:, 1].unsqueeze(1) + 1
        detF = Fxx * Fyy - Fxy * Fyx
        C11 = Fxx * Fxx + Fyx * Fyx
        C12 = Fxx * Fxy + Fyx * Fyy
        C21 = Fxy * Fxx + Fyy * Fyx
        C22 = Fxy * Fxy + Fyy * Fyy
        J = detF
        traceC = C11 + C22
        I1 = traceC
        trace_C2 = C11 * C11 + C12 * C21 + C21 * C12 + C22 * C22
        I2 = 0.5 * (traceC ** 2 - trace_C2)
        strainEnergy = self.param_c * (J - 1) ** 2 - self.param_d * torch.log(J) + self.param_c1 * (I1 - 2) + self.param_c2 * (I2 - 1)
        return strainEnergy

    # ---------------------------------------------------------------------------------------
    # Purpose: calculate Neo-Hookean potential energy in 3D
    # ---------------------------------------------------------------------------------------
    def NeoHookean3D(self, u, x):
        duxdxyz = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxyz = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duzdxyz = grad(u[:, 2].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        Fxx = duxdxyz[:, 0].unsqueeze(1) + 1
        Fxy = duxdxyz[:, 1].unsqueeze(1) + 0
        Fxz = duxdxyz[:, 2].unsqueeze(1) + 0
        Fyx = duydxyz[:, 0].unsqueeze(1) + 0
        Fyy = duydxyz[:, 1].unsqueeze(1) + 1
        Fyz = duydxyz[:, 2].unsqueeze(1) + 0
        Fzx = duzdxyz[:, 0].unsqueeze(1) + 0
        Fzy = duzdxyz[:, 1].unsqueeze(1) + 0
        Fzz = duzdxyz[:, 2].unsqueeze(1) + 1
        detF = Fxx * (Fyy * Fzz - Fyz * Fzy) - Fxy * (Fyx * Fzz - Fyz * Fzx) + Fxz * (Fyx * Fzy - Fyy * Fzx)
        trC = Fxx ** 2 + Fxy ** 2 + Fxz ** 2 + Fyx ** 2 + Fyy ** 2 + Fyz ** 2 + Fzx ** 2 + Fzy ** 2 + Fzz ** 2
        strainEnergy = 0.5 * self.lam * (torch.log(detF) * torch.log(detF)) - self.mu * torch.log(detF) + 0.5 * self.mu * (trC - 3)
        return strainEnergy

    # ---------------------------------------------------------------------------------------
    # Purpose: calculate Neo-Hookean potential energy in 2D
    # ---------------------------------------------------------------------------------------
    def NeoHookean2D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        Fxx = duxdxy[:, 0].unsqueeze(1) + 1
        Fxy = duxdxy[:, 1].unsqueeze(1) + 0
        Fyx = duydxy[:, 0].unsqueeze(1) + 0
        Fyy = duydxy[:, 1].unsqueeze(1) + 1
        detF = Fxx * Fyy - Fxy * Fyx
        trC = Fxx ** 2 + Fxy ** 2 + Fyx ** 2 + Fyy ** 2
        strainEnergy = 0.5 * self.lam * (torch.log(detF) * torch.log(detF)) - self.mu * torch.log(detF) + 0.5 * self.mu * (trC - 2)
        # strainEnergy = self.C10 * (trC - 2) + (1/self.D1) * (detF - 1)**2 
        return strainEnergy
        
    def NeoHookeanV22D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        Fxx = duxdxy[:, 0].unsqueeze(1) + 1
        Fxy = duxdxy[:, 1].unsqueeze(1) + 0
        Fyx = duydxy[:, 0].unsqueeze(1) + 0
        Fyy = duydxy[:, 1].unsqueeze(1) + 1
        detF = Fxx * Fyy - Fxy * Fyx
        # print('detF = ',str(detF))
        # print('Fxx = ',str(Fxx))
        # print('Fxy = ',str(Fxy))
        # print('Fyx = ',str(Fyx))
        # print('Fyy = ',str(Fyy))
        # print('detF = ')
        # print(detF)
        # detF = torch.abs(detF) # IMPORTANT ADDED TO AVOID NAN RESULTS NEED TO VERIFY
        
        trC = Fxx ** 2 + Fxy ** 2 + Fyx ** 2 + Fyy ** 2 + 1.0
        # print('trC = ',str(trC))
        
        Icbar = (detF**(-2.0/3.0))*trC
        strainEnergy = self.C10 * (Icbar - 3) + (1.0/self.D1) * (detF - 1.0)**2
        # strainEnergy = strainEnergy/strainEnergy 
        return strainEnergy,Fxx,Fxy,Fyx,Fyy
    
    def NeoHookeanV2SRI2D(self, ud, xd, uv, xv):
        duxdxy1 = grad(ud[:, 0].unsqueeze(1), xd, torch.ones(xd.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy1 = grad(ud[:, 1].unsqueeze(1), xd, torch.ones(xd.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        Fxx1 = duxdxy1[:, 0].unsqueeze(1) + 1
        Fxy1 = duxdxy1[:, 1].unsqueeze(1) + 0
        Fyx1 = duydxy1[:, 0].unsqueeze(1) + 0
        Fyy1 = duydxy1[:, 1].unsqueeze(1) + 1
        detF1 = Fxx1 * Fyy1 - Fxy1 * Fyx1
        
        # print('detF = ')
        # print(detF)
        # detF = torch.abs(detF) # IMPORTANT ADDED TO AVOID NAN RESULTS NEED TO VERIFY
        
        trC1 = Fxx1 ** 2 + Fxy1 ** 2 + Fyx1 ** 2 + Fyy1 ** 2 + 1.0
        Icbar1 = (detF1**(-2.0/3.0))*trC1
        strainEnergy1 = self.C10 * (Icbar1 - 3) 
        # strainEnergy = strainEnergy/strainEnergy 
        
        duxdxy2 = grad(uv[:, 0].unsqueeze(1), xv, torch.ones(xv.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy2 = grad(uv[:, 1].unsqueeze(1), xv, torch.ones(xv.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        Fxx2 = duxdxy2[:, 0].unsqueeze(1) + 1
        Fxy2 = duxdxy2[:, 1].unsqueeze(1) + 0
        Fyx2 = duydxy2[:, 0].unsqueeze(1) + 0
        Fyy2 = duydxy2[:, 1].unsqueeze(1) + 1
        detF2 = Fxx2 * Fyy2 - Fxy2 * Fyx2
        
        
        strainEnergy2 =  (1.0/self.D1) * (detF2 - 1.0)**2
        
        return strainEnergy1,strainEnergy2,Fxx1,Fxy1,Fyx1,Fyy1,Fxx2,Fxy2,Fyx2,Fyy2
        
    def NeoHookeanV32D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        Fxx = duxdxy[:, 0].unsqueeze(1) + 1
        Fxy = duxdxy[:, 1].unsqueeze(1) + 0
        Fyx = duydxy[:, 0].unsqueeze(1) + 0
        Fyy = duydxy[:, 1].unsqueeze(1) + 1
        detF = Fxx * Fyy - Fxy * Fyx
        
        # print('detF = ')
        # print(detF)
        # detF = torch.abs(detF) # IMPORTANT ADDED TO AVOID NAN RESULTS NEED TO VERIFY
        
        trC = Fxx ** 2 + Fxy ** 2 + Fyx ** 2 + Fyy ** 2 + 1.0
        Icbar = (detF**(-2.0/3.0))*trC
        strainEnergy = self.C10 * (Icbar - 3) + (1.0/self.D1) * (detF - 1.0)**2
        strainEnergy = strainEnergy*detF
        return strainEnergy,Fxx,Fxy,Fyx,Fyy
    
    
    def NeoHookeanV42D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        Fxx = duxdxy[:, 0].unsqueeze(1) + 1
        Fxy = duxdxy[:, 1].unsqueeze(1) + 0
        Fyx = duydxy[:, 0].unsqueeze(1) + 0
        Fyy = duydxy[:, 1].unsqueeze(1) + 1
        detF = Fxx * Fyy - Fxy * Fyx
        
        
        
        # print('detF = ')
        # print(detF)
        # detF = torch.abs(detF) # IMPORTANT ADDED TO AVOID NAN RESULTS NEED TO VERIFY
        
        trC = Fxx ** 2 + Fxy ** 2 + Fyx ** 2 + Fyy ** 2 + 1.0
        Icbar = (detF**(-2.0/3.0))*trC
        strainEnergy = self.C10 * (Icbar - 3) + (1.0/self.D1) * (detF - 1.0)**2
        strainEnergy = strainEnergy/detF
        return strainEnergy,Fxx,Fxy,Fyx,Fyy
        
    def NeoHookeanV52D(self, u, x,F11_old, F12_old, F21_old, F22_old):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        F11r = duxdxy[:, 0].unsqueeze(1) + 1
        F12r = duxdxy[:, 1].unsqueeze(1) + 0
        F21r = duydxy[:, 0].unsqueeze(1) + 0
        F22r = duydxy[:, 1].unsqueeze(1) + 1
        # print('F11r = ',str(F11r[0]))
        # print('F12r = ',str(F12r))
        # print('F21r = ',str(F21r))
        # print('F22r = ',str(F22r))
        
        # print('F11_old = ',str(F11_old))
        # print('F12_old = ',str(F12_old))
        # print('F21_old = ',str(F21_old))
        # print('F22_old = ',str(F22_old))
        
        F11 = F11r*F11_old + F12r*F21_old
        F12 = F11r*F12_old + F12r*F22_old
        F21 = F21r*F11_old + F22r*F21_old
        F22 = F21r*F12_old + F22r*F22_old
        
        # print('F11 = ',str(F11[0]))
        # print('F12 = ',str(F12))
        # print('F21 = ',str(F21))
        # print('F22 = ',str(F22))
        
        
        
        detF = F11 * F22 - F12 * F21
        
        # print('detF = ',str(detF)) 
        # print('detF = ')
        # print(detF)
        # detF = torch.abs(detF) # IMPORTANT ADDED TO AVOID NAN RESULTS NEED TO VERIFY
        
        trC = F11 ** 2 + F12 ** 2 + F21 ** 2 + F22 ** 2 + 1.0
        Icbar = (detF**(-2.0/3.0))*trC
        strainEnergy = self.C10 * (Icbar - 3) + (1.0/self.D1) * (detF - 1.0)**2
        # strainEnergy = strainEnergy/strainEnergy 
        return strainEnergy,F11,F12,F21,F22
        
    def area2D(self, u, x):
        print('shape of x[0] = ')
        print(x.shape[0])
        strainEnergy = torch.ones((x.shape[0],1))
        print('shape of strainEnergy = ')
        print(strainEnergy.shape)
        
        return strainEnergy
    # ---------------------------------------------------------------------------------------
    # Purpose: calculate Linear Elasticity Plane Stress potential energy in 2D
    # ---------------------------------------------------------------------------------------
    def LinearElasticityPlaneStress2D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        u_x = duxdxy[:, 0].unsqueeze(1) 
        u_y = duxdxy[:, 1].unsqueeze(1)
        v_x = duydxy[:, 0].unsqueeze(1) 
        v_y = duydxy[:, 1].unsqueeze(1) 
        u_xy = u_y + v_x
        sigmaX = self.c11*u_x + self.c12*v_y
        sigmaY = self.c21*u_x + self.c22*v_y
        tauXY = self.c33*u_xy        
        strainEnergy = 0.5*(sigmaX*u_x + sigmaY*v_y + tauXY*u_xy)
        return strainEnergy,sigmaX,sigmaY,tauXY
    
    def LinearElasticityPlaneStrain2D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        u_x = duxdxy[:, 0].unsqueeze(1) 
        u_y = duxdxy[:, 1].unsqueeze(1)
        v_x = duydxy[:, 0].unsqueeze(1) 
        v_y = duydxy[:, 1].unsqueeze(1) 
        u_xy = u_y + v_x
        sigmaX = self.c11*u_x + self.c12*v_y
        sigmaY = self.c21*u_x + self.c22*v_y
        tauXY = self.c33*u_xy        
        strainEnergy = 0.5*(sigmaX*u_x + sigmaY*v_y + tauXY*u_xy)
        return strainEnergy
        
    def LinearElasticityPlaneStrainPolar2D(self, u, x):        
        theta = x[:,0].unsqueeze(1)
        r = x[:,1].unsqueeze(1)
        u_theta = u[:,0].unsqueeze(1)
        u_r = u[:,1].unsqueeze(1)
        duthetadthetar = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev),
                           create_graph=True, retain_graph=True)[0]
        durdthetar = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev),
                       create_graph=True, retain_graph=True)[0]
        du_theta_dtheta = duthetadthetar[:, 0].unsqueeze(1) 
        du_theta_dr = duthetadthetar[:, 1].unsqueeze(1)
        du_r_dtheta = durdthetar[:, 0].unsqueeze(1) 
        du_r_dr = durdthetar[:, 1].unsqueeze(1) 
        
        epsilon_r = du_r_dr
        epsilon_theta = 1/r*(u_r + du_theta_dtheta)
        epsilon_rtheta = 0.5*(du_r_dtheta/r + du_theta_dr - u_theta/r) 
        
        
        sigmatheta = self.c11*epsilon_theta + self.c12*epsilon_r
        sigmar = self.c21*epsilon_theta + self.c22*epsilon_r
        sigmartheta = self.c33*epsilon_rtheta

        strainEnergytimesr = 0.5*(sigmatheta*epsilon_theta + sigmar*epsilon_r + sigmartheta*epsilon_rtheta)*r
        # strainEnergytimesr = 0.5*(sigmatheta*epsilon_theta + sigmar*epsilon_r + sigmartheta*epsilon_rtheta)
        return strainEnergytimesr
    
    def EulerBernoulli1D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        # duxxdxy = grad(duxdxy[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        # duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev))[0]
        duxxdxy = grad(duxdxy[:, 0].unsqueeze(1), x,torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        w_x = duxdxy[:, 0].unsqueeze(1) 
        w_xx = duxxdxy[:, 0].unsqueeze(1) 
        print(w_x)
        print(w_xx)
        # print(w_xx)
        #print('I')        
        #print(self.I)
        #print('E')        
        #print(self.E)
        strainEnergy = 0.5*self.E*self.I*(w_xx**2) 
        print(strainEnergy)
        return strainEnergy, w_x
    
    
    def Timoshenko1D(self, u, x):        
        dwdx = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]        
        w_x = dwdx[:, 0].unsqueeze(1) 
        dthetadx = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        theta_x = dthetadx[:, 0].unsqueeze(1)        
        bendingEnergy = 0.5*self.E*self.I*(theta_x**2)
        shearEnergy = 0.5*self.G*self.A*self.kz*((w_x -u[:, 1].unsqueeze(1))**2)
        strainEnergy =  bendingEnergy + shearEnergy
        #print('shearEnergy = ',str(shearEnergy))
        return strainEnergy
    
    def CPT2D(self, u, x):
        dwdxdwdy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        d2wdx2d2wdxdy = grad(dwdxdwdy[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        d2wdydxd2wdy2 = grad(dwdxdwdy[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        dwdx = dwdxdwdy[:, 0].unsqueeze(1)
        dwdy = dwdxdwdy[:, 1].unsqueeze(1)
        d2wdx2 = d2wdx2d2wdxdy[:,0].unsqueeze(1)
        d2wdxdy = d2wdx2d2wdxdy[:,1].unsqueeze(1) 
        d2wdydx = d2wdydxd2wdy2[:,0].unsqueeze(1)
        d2wdy2 = d2wdydxd2wdy2[:,1].unsqueeze(1)        
        D = self.E*self.h**3/(12.0*(1-self.nu**2))        
        strainEnergy = 0.5*D*((d2wdx2)**2 + 2.0*self.nu*d2wdx2*d2wdy2 + (d2wdy2)**2 + 2.0*(1-self.nu)*d2wdxdy**2)
        return strainEnergy
        
    def MPT2D(self, u, x):
        phix = u[:, 1].unsqueeze(1)
        phiy = u[:, 2].unsqueeze(1)
        dwdxdwdy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        dphixdxdphixdy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        dphiydxdphiydy = grad(u[:, 2].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]        
        dwdx = dwdxdwdy[:, 0].unsqueeze(1)
        dwdy = dwdxdwdy[:, 1].unsqueeze(1)
        dphixdx = dphixdxdphixdy[:, 0].unsqueeze(1)
        dphixdy = dphixdxdphixdy[:, 1].unsqueeze(1)
        dphiydx = dphiydxdphiydy[:, 0].unsqueeze(1)
        dphiydy = dphiydxdphiydy[:, 1].unsqueeze(1)
        D1 = self.E*self.h**3/(12.0*(1-self.nu**2))
        D2 = self.E*self.h**3/(24.0*(1+self.nu))
        D3 = self.E*self.h*self.kz/(2.0*(1+self.nu))
        term1 = D1*(dphixdx**2 + 2.0*self.nu*dphixdx*dphiydy + dphiydy**2 )    
        term2 = D2*(dphixdy**2 + 2.0*dphiydx*dphixdy + dphiydx**2 )
        term3 = D3*(phix**2 + 2.0*phix*dwdx + dwdx**2  + phiy**2 + 2.0*phiy*dwdy + dwdy**2)        
        strainEnergy = 0.5*(term1 + term2 + term3)
        return strainEnergy
        
        
    def Solid3D(self, u, x):
        dudxyz = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        dvdxyz = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        dwdxyz = grad(u[:, 2].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        u_x = dudxyz[:, 0].unsqueeze(1) 
        u_y = dudxyz[:, 1].unsqueeze(1)
        u_z = dudxyz[:, 2].unsqueeze(1)
        v_x = dvdxyz[:, 0].unsqueeze(1) 
        v_y = dvdxyz[:, 1].unsqueeze(1) 
        v_z = dvdxyz[:, 2].unsqueeze(1)
        w_x = dwdxyz[:, 0].unsqueeze(1) 
        w_y = dwdxyz[:, 1].unsqueeze(1) 
        w_z = dwdxyz[:, 2].unsqueeze(1)
        gamma_xy = u_y + v_x
        gamma_yz = v_z + w_y
        gamma_zx = u_z + w_x
        
        sigmaX = self.c11*u_x + self.c12*v_y + self.c13*w_z
        sigmaY = self.c21*u_x + self.c22*v_y + self.c23*w_z
        sigmaZ = self.c31*u_x + self.c32*v_y + self.c33*w_z
        tauXY = self.c44*gamma_xy
        tauYZ = self.c55*gamma_yz
        tauZX = self.c66*gamma_zx
        
        strainEnergy = 0.5*(sigmaX*u_x + sigmaY*v_y + sigmaZ*w_z + tauYZ*gamma_yz + tauZX*gamma_zx + tauXY*gamma_xy)
        
        return strainEnergy
    
    def PhaseFieldPlaneStrain2D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        dsdxy = grad(u[:, 2].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        e11 = duxdxy[:, 0].unsqueeze(1) 
        e12 = duxdxy[:, 1].unsqueeze(1)
        e21 = duydxy[:, 0].unsqueeze(1) 
        e22 = duydxy[:, 1].unsqueeze(1)
        u1 = u[:, 0].unsqueeze(1)
        u2 = u[:, 1].unsqueeze(1)
        s = u[:, 2].unsqueeze(1)
        
        s_1 = dsdxy[:, 0].unsqueeze(1) 
        s_2 = dsdxy[:, 1].unsqueeze(1)        
        absDeltasSquare = s_1**2 + s_2**2        
        
        DeltaudotDeltasunit1 = ((e11*s_1 + e12*s_2)**2)/(absDeltasSquare)    
        DeltaudotDeltasunit2 = ((e21*s_1 + e22*s_2)**2)/(absDeltasSquare)
        # bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + (1-s)**2*self.mu*(e11**2 + e22**2 + e12**2 + e21**2) 
        # bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + (1-s)**2*self.mu*(e11**2 + e22**2 + 2*(0.5*(e12+e21))**2)
        bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + (1-s)**2*self.mu*(e11**2 + e22**2 + 2*(0.5*(e12+e21))**2)
        # bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + (1-s)**2*self.mu*(e11**2 + e22**2 + 2*(e12)**2)
        # bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + self.mu*(e11**2 + e22**2 + 2*(0.5*(e12+e21))**2)        
        # unpinningEnergy = 0.5*self.gamma*(s**2/self.epsilon + self.epsilon*absDeltasSquare)
        # unpinningEnergy = 0.5*self.gamma*(s**2/self.epsilon)
        unpinningEnergy = 0.5*self.gamma*(s**2/self.epsilon)
        # unpinningEnergy = 0.5*self.gamma*(s**2 + absDeltasSquare)
        # unpinningEnergy = 0.5*self.gamma*(self.epsilon*absDeltasSquare)
        surfacePlasticEnergy = self.yieldStress*s**2*(DeltaudotDeltasunit1 + DeltaudotDeltasunit2)**(0.5)
        strainEnergy = bulkEnergy + unpinningEnergy + surfacePlasticEnergy        
        return strainEnergy, bulkEnergy, unpinningEnergy, surfacePlasticEnergy, e12,e21
        
        
        
    def PhaseFieldPlaneStrain2DSFGrad(self, u, x, u_grad):
        # print('shape of u =', str(u.shape))
        # print('shape of u_grad =', str(u_grad.shape))
        # print(u_grad)
        u1 = u[:, 0].unsqueeze(1)
        u2 = u[:, 1].unsqueeze(1)
        s = u[:, 2].unsqueeze(1)
        
        
        e11 = u_grad[:, 0].unsqueeze(1) 
        e21 = u_grad[:, 1].unsqueeze(1)
        s_1 = u_grad[:, 2].unsqueeze(1) 
        e12 = u_grad[:, 3].unsqueeze(1) 
        e22 = u_grad[:, 4].unsqueeze(1)        
        s_2 = u_grad[:, 5].unsqueeze(1)        
        
        # e11 = u_grad[:, 0]
        # e21 = u_grad[:, 1]
        # s_1 = u_grad[:, 2] 
        # e12 = u_grad[:, 3] 
        # e22 = u_grad[:, 4]        
        # s_2 = u_grad[:, 5]       
        
        absDeltasSquare = s_1**2 + s_2**2        
        
        DeltaudotDeltasunit1 = ((e11*s_1 + e12*s_2)**2)/(absDeltasSquare)    
        DeltaudotDeltasunit2 = ((e21*s_1 + e22*s_2)**2)/(absDeltasSquare)
        # bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + (1-s)**2*self.mu*(e11**2 + e22**2 + e12**2 + e21**2) 
        # bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + (1-s)**2*self.mu*(e11**2 + e22**2 + 2*(0.5*(e12+e21))**2)
        bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + (1-s)**2*self.mu*(e11**2 + e22**2 + 2*(0.5*(e12+e21))**2)
        # bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + self.mu*(e11**2 + e22**2 + 2*(0.5*(e12+e21))**2)
        # bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + (1-s)**2*self.mu*(e11**2 + e22**2 + 2*(e12)**2)
        # bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + self.mu*(e11**2 + e22**2 + 2*(0.5*(e12+e21))**2)        
        # unpinningEnergy = 0.5*self.gamma*(s**2/self.epsilon + self.epsilon*absDeltasSquare)
        # unpinningEnergy = 0.5*self.gamma*(s**2/self.epsilon)
        
        
        unpinningEnergy = 0.5*self.gamma*(s**2/self.epsilon)
        # unpinningEnergy = 0.0
        # unpinningEnergy = 0.5*self.gamma*(s**2 + absDeltasSquare)
        # unpinningEnergy = 0.5*self.gamma*(self.epsilon*absDeltasSquare)
        # surfacePlasticEnergy = self.yieldStress*s**2*(DeltaudotDeltasunit1 + DeltaudotDeltasunit2)**(0.5)
        
        surfacePlasticEnergy = 0.0
        strainEnergy = bulkEnergy  + unpinningEnergy
        # strainEnergy = torch.from_numpy(strainEnergy).float()                
        # print(strainEnergy.shape)
        # strainEnergy = torch.reshape(strainEnergy,(strainEnergy.shape[0],1))
        # print(strainEnergy.shape)
        # bulkEnergy = torch.from_numpy(bulkEnergy).float()                        
        # bulkEnergy = torch.reshape(bulkEnergy,(bulkEnergy.shape[0],1))
        
        return strainEnergy, bulkEnergy, unpinningEnergy, surfacePlasticEnergy, e12,e21
        
                
    
    def PhaseFieldPlaneStrainBulkUnpin2D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        dsdxy = grad(u[:, 2].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        e11 = duxdxy[:, 0].unsqueeze(1) 
        e12 = 0.5*(duxdxy[:, 1].unsqueeze(1) + duydxy[:, 0].unsqueeze(1)) 
        e21 = 0.5*(duxdxy[:, 1].unsqueeze(1) + duydxy[:, 0].unsqueeze(1))
        e22 = duydxy[:, 1].unsqueeze(1)        
        s = u[:, 2].unsqueeze(1)
        s_1 = dsdxy[:, 0].unsqueeze(1) 
        s_2 = dsdxy[:, 1].unsqueeze(1)
        gamma12 = e12 + e21
        sigma11 = self.c11*e11 + self.c12*e22
        sigma22 = self.c21*e11 + self.c22*e22
        tau12 = self.c33*gamma12        
        
        bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + (1-s)**2*self.mu*(e11**2 + e22**2 + 2*(e12**2)) 
        # bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + self.mu*(e11**2+2*(e12**2)) + (1-s)**2*self.mu*(e22**2) 
        unpinningEnergy = 0.5*self.gamma*(s**2)
        
        
        strainEnergy = bulkEnergy + unpinningEnergy         
        return strainEnergy, bulkEnergy, unpinningEnergy, sigma11, sigma22, tau12, e11,e12,e21,e22,s_1, s_2
        
    
    def PhaseFieldPlaneStrainBulk2D(self, u, x):
        duxdxy = grad(u[:, 0].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        duydxy = grad(u[:, 1].unsqueeze(1), x, torch.ones(x.size()[0], 1, device=dev), create_graph=True, retain_graph=True)[0]
        

        e11 = duxdxy[:, 0].unsqueeze(1) 
        e12 = 0.5*(duxdxy[:, 1].unsqueeze(1) + duydxy[:, 0].unsqueeze(1))
        e21 = 0.5*(duxdxy[:, 1].unsqueeze(1) + duydxy[:, 0].unsqueeze(1)) 
        e22 = duydxy[:, 1].unsqueeze(1)
        
        u1 = u[:, 0].unsqueeze(1)
        u2 = u[:, 1].unsqueeze(1)
        
        
        gamma12 = e12 + e21
        sigma11 = self.c11*e11 + self.c12*e22
        sigma22 = self.c21*e11 + self.c22*e22
        tau12 = self.c33*gamma12        
        strainEnergy2 = 0.5*(sigma11*e11 + sigma22*e22 + tau12*gamma12)
        bulkEnergy = 0.5*self.lamda*(e11 + e22)**2 + self.mu*(e11**2 + e22**2 + 2*(e12**2))        
        strainEnergy = bulkEnergy         
        return strainEnergy,strainEnergy2, sigma11, sigma22, tau12, e11,e12,e21,e22

    
    

        
        
        
        