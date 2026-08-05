"""
@author: sfmt4368 (Simon), texa5140 (Cosmin), minh.nguyen@ikm.uni-hannover.de

Implements the 2D Hyperelastic beam models (Neo-Hookean)
"""

import define_structure_v2prob7 as des
from dem_hyperelasticity.Multi2LayerNet import *
from dem_hyperelasticity import EnergyModel as md
from dem_hyperelasticity import Utility as util
import config_mod_v2prob7 as cf
#from dem_hyperelasticity.Beam2D import config as cf
from dem_hyperelasticity.IntegrationLoss import *
from dem_hyperelasticity.EnergyModel import *
import numpy as np
import time
import torch
from resultsfromtxt import*
from gaussintegrationpoints import*
from tractfreeedgefrminp import*
import matplotlib.tri as tri
from vertexfrmnodecoord import*

mpl.rcParams['figure.dpi'] = 100
# fix random seeds
axes = {'labelsize' : 'large'}
font = {'family' : 'serif',
        'weight' : 'normal',
        'size'   : 17}
legend = {'fontsize': 'medium'}
lines = {'linewidth': 3,
         'markersize' : 7}
mpl.rc('font', **font)
mpl.rc('axes', **axes)
mpl.rc('legend', **legend)
mpl.rc('lines', **lines)


class DeepEnergyMethod:
    # Instance attributes
    def __init__(self, model, numIntType, energy, dim):
        # self.data = data
        self.model = MultiLayerNet(model[0], model[1], model[2])
        self.model = self.model.to(dev)
        self.intLoss = IntegrationLoss(numIntType, dim)
        self.energy = energy
        # self.post = PostProcessing(energy, dim)
        self.dim = dim
        

    def train_model(self, shape, dxdydz, data, neumannBC, dirichletBC, wgtintg, iteration, learning_rate, n):
        x = torch.from_numpy(data).float()
        weightsintg = torch.from_numpy(wgtintg).float()
        x = x.to(dev)
        x.requires_grad_(True)
        vertex,node_info,ele_info = vertexfrminp(cf.filename)
        vertex = torch.from_numpy(vertex).float()
        J_inv_x_dpsi_vec = self.getJ_inv_x_dpsi(vertex)
        # get tensor inputs and outputs for boundary conditions
        # -------------------------------------------------------------------------------
        #                             Dirichlet BC
        # -------------------------------------------------------------------------------
        
        # ----------------------------------------------------------------------------------
        # Minimizing loss function (energy and boundary conditions)
        # ----------------------------------------------------------------------------------
        optimizer = torch.optim.LBFGS(self.model.parameters(), lr=learning_rate, max_iter=1)
        start_time = time.time()        
        lossArray = []
        for t in range(iteration):
            # Zero gradients, perform a backward pass, and update the weights.
            def closure():
                it_time = time.time()
                # ----------------------------------------------------------------------------------
                # Internal Energy
                # ----------------------------------------------------------------------------------
                u_pred = self.getU(x,n)
                u_pred.double()
                # time_4 = time.time()
                storedEnergy,F11,F12,F21,F22 = self.NeoHookeanV22D(u_pred, x,J_inv_x_dpsi_vec,ele_info)                
                # time_5 = time.time()
                # print('time for storedEnergy = ',str(time_5-time_4))
                
                totalstoredEnergy = torch.bmm((storedEnergy).unsqueeze(1), weightsintg.unsqueeze(1))
                # time_6 = time.time()
                # print('time for torchbmm = ',str(time_6-time_5))
                internal2 = torch.sum(totalstoredEnergy)
                # time_7 = time.time()
                # print('time for sum torch = ',str(time_7-time_6))
                # energy_loss = internal2
                loss = internal2 
                optimizer.zero_grad()
                loss.backward()
                # time_8 = time.time()
                # print('time for loss = ',str(time_8-time_7))
                if (t+1) % 1000 == 0:
                    print('Iter: %d Loss: %.9e Time: %.3e'
                          % (t + 1, loss.item(), time.time() - it_time))                
                lossArray.append(loss.data)
                if t + 1 == iteration:                    
                    print('min potential = ',str(internal2.item()))      
                    fpoten.write(str(internal2.item()))
                    fpoten.write('\n')
                    weightsfilename = 'Weights/trainedweights10ksv1ls' + str(n) + '.pth'
                    torch.save(self.model.state_dict(),weightsfilename)
                    f1 = plt.figure()
                    plt.plot(lossArray)                    
                    filenamef0 = "LossPlotstep" + str(n) + ".pdf"
                    f1.savefig(filenamef0,bbox_inches="tight")
                    plt.close(f1)
                return loss
            optimizer.step(closure)
        elapsed = time.time() - start_time
        print('Training time: %.4f' % elapsed)
    
    def vertexfrmnodecoordtorch(self, nodes_x, nodes_y, ele_info):
        vertex = torch.zeros((ele_info.shape[0], 8))
        
        node_indices = torch.from_numpy(ele_info[:, 1:5]).long() - 1
        vertex[:, 0] = nodes_x[node_indices[:, 0]]
        vertex[:, 1] = nodes_y[node_indices[:, 0]]
        vertex[:, 2] = nodes_x[node_indices[:, 1]]
        vertex[:, 3] = nodes_y[node_indices[:, 1]]
        vertex[:, 4] = nodes_x[node_indices[:, 2]]
        vertex[:, 5] = nodes_y[node_indices[:, 2]]
        vertex[:, 6] = nodes_x[node_indices[:, 3]]
        vertex[:, 7] = nodes_y[node_indices[:, 3]]
        
        return vertex
    
    def getJ_inv_x_dpsi(self,vertex):
        numGauss = 1 
        dof = 2
        numElems = vertex.shape[0]
        gpval = 0.0
        gpParamUV = torch.tensor([[gpval],[gpval]])
        def shape_funct(zeta,eta):
            psi1 = 0.25*(1-zeta)*(1-eta)
            psi2 = 0.25*(1+zeta)*(1-eta)
            psi3 = 0.25*(1+zeta)*(1+eta)
            psi4 = 0.25*(1-zeta)*(1+eta)            
            psi = [psi1,psi2,psi3,psi4]
            return psi
        
        def shape_funct_derivatives(zeta,eta):
            dpsi1dzeta = -0.25*(1-eta)
            dpsi2dzeta = 0.25*(1-eta)
            dpsi3dzeta = 0.25*(1+eta)
            dpsi4dzeta = -0.25*(1+eta)
            dpsi1deta = -0.25*(1-zeta)
            dpsi2deta = -0.25*(1+zeta)
            dpsi3deta = 0.25*(1+zeta)
            dpsi4deta = 0.25*(1-zeta)            
            dpsi = torch.tensor([dpsi1dzeta,dpsi2dzeta,dpsi3dzeta,dpsi4dzeta,dpsi1deta,dpsi2deta,dpsi3deta,dpsi4deta])
            return dpsi
        
        def jacobian_ele(dpsi,vertex):
            dpsi_mat = torch.reshape(dpsi,(2,4))
            vertex_mat = vertex.reshape(4,2)            
            J  = torch.matmul(dpsi_mat,vertex_mat)
            detJ = abs(torch.linalg.det(J))
            J_inv  = torch.linalg.inv(J)
            J_inv_x_dpsi = torch.matmul(J_inv,dpsi_mat)
            return J_inv_x_dpsi
        
        indexPt = 0
        J_inv_x_dpsi_vec = torch.zeros((numElems, 8))
        for iElem in range(numElems):            
            #Jacobian of the transformation from the reference element [-1,1]
            dpsi = shape_funct_derivatives(gpParamUV[0],gpParamUV[1])
            J_inv_x_dpsi = jacobian_ele(dpsi,vertex[iElem,:])
            J_inv_x_dpsi_vec[indexPt,:] = J_inv_x_dpsi.flatten()
            indexPt = indexPt + 1
        return J_inv_x_dpsi_vec
    
    def getGradIntPts(self,u_pred_mat,J_inv_x_dpsi_vec):
        '''
        Generate quadrature points inside the domain
        Input: numElemU - number of subdivisions in the u 
                   direction in the parameter space
               numGauss - number of Gauss quadrature points for each subdivision
        Output: xPhys, wgtPhy - arrays containing the x coordinate
                                    of the points and the corresponding weights
        '''
        # Allocate quadPts array
        #generate points for each element
        indexPt = 0
        numElems = u_pred_mat.shape[0]
        numGauss = 1
        grad_u = torch.zeros(numElems*numGauss**2,4)
        # Reshape u_pred_mat and J_inv_x_dpsi_vec outside the loop
        u_pred_mat = u_pred_mat.reshape(numElems, 4, 2)
        J_inv_x_dpsi_vec = J_inv_x_dpsi_vec.reshape(numElems * numGauss ** 2, 2, 4)

        grad_u = torch.zeros((numElems, 4), dtype=torch.float32)

        for intgPt in range(numElems):
            # Compute iElem using NumPy functions
            # iElem = ((intgPt + 1) // 4) - 1

            u_elem_mat = u_pred_mat[intgPt]  # No need to reshape

            J_inv_x_dpsi = J_inv_x_dpsi_vec[intgPt]  # No need to reshape

            # Use torch.matmul directly for matrix multiplication
            grad_u_mat = torch.matmul(J_inv_x_dpsi, u_elem_mat)

            # Assign grad_u_mat values to grad_u using slicing
            grad_u[intgPt, :] = grad_u_mat.flatten()

        return grad_u

        

    def NeoHookeanV22D(self, u, x,J_inv_x_dpsi_vec,ele_info):
        C10 =cf.C10
        D1 = cf.D1
        # time_1 = time.time()        
        u_pred_mat = self.vertexfrmnodecoordtorch(u[:,0],u[:,1],ele_info)
        # time_2 = time.time()
        # print('time for u_pred_mat = ',str(time_2-time_1))
        
        grad_u = self.getGradIntPts(u_pred_mat,J_inv_x_dpsi_vec)
        # time_3 = time.time()
        # print('time for grad_u = ',str(time_3-time_2))
        # grad_u = torch.from_numpy(grad_u)
        
        Fxx = grad_u[:, 0] + 1
        
        Fxy = grad_u[:, 1] + 0
        Fyx = grad_u[:, 2] + 0
        Fyy = grad_u[:, 3] + 1
        
        detF = Fxx * Fyy - Fxy * Fyx
        
        trC = Fxx ** 2 + Fxy ** 2 + Fyx ** 2 + Fyy ** 2 + 1.0
        
        Icbar = (detF**(-2.0/3.0))*trC
        # print('Fxx = ',str(Fxx))
        # print('Fxy = ',str(Fxy))
        # print('Fyx = ',str(Fyx))
        # print('Fyy = ',str(Fyy))
        # print('detF = ',str(detF))
        strainEnergy = C10 * (Icbar - 3) + (1.0/D1) * (detF - 1.0)**2
        strainEnergy = strainEnergy.unsqueeze(1)
        return strainEnergy,Fxx,Fxy,Fyx,Fyy

    def getU(self, x, n):
        ang_rot = cf.ang_rot
        Length = cf.Length
        dispstep = -0.1       
        delta_y = n*dispstep
        u = self.model(x)
        m = -np.cos(ang_rot)/np.sin(ang_rot)
        c = Length*np.sin(ang_rot) - Length*m*np.cos(ang_rot)
        Ux = (x[:, 1] - m*x[:, 0])*(x[:, 1] - m*x[:, 0]- c)/(c)*u[:, 0]
        Uy = delta_y + delta_y*(x[:, 1] - m*x[:, 0]- c)/(c) + \
        (x[:, 1] -m*x[:, 0])*(x[:, 1] - m*x[:, 0]- c)/(c)*u[:, 1]    
        Ux = Ux.reshape(Ux.shape[0], 1)
        Uy = Uy.reshape(Uy.shape[0], 1)
        u_pred = torch.cat((Ux, Uy), -1)
        return u_pred

    # --------------------------------------------------------------------------------
    # Evaluate model to obtain:
    # 1. U - Displacement
    # 2. E - Green Lagrange Strain
    # 3. S - 2nd Piola Kirchhoff Stress
    # 4. F - Deformation Gradient
    # Date implement: 20.06.2019
    # --------------------------------------------------------------------------------
    def evaluate_model(self, x, y, z, n):        
        
        # self.model.load_state_dict(torch.load('TrainedModel.pth'))
        energy_type = self.energy.type
        # mu = self.energy.mu
        # lmbda = self.energy.lam
        C10 = self.energy.C10
        D1 = self.energy.D1
        Length = cf.Length 
        dim = self.dim
        if dim == 2:
            Nx = cf.num_test_x
            Ny = cf.num_test_y           
            x1D = x.flatten()
            y1D = y.flatten()
            xy = np.concatenate((np.array([x1D]).T, np.array([y1D]).T), axis=-1)
            xy_tensor = torch.from_numpy(xy).float()
            xy_tensor = xy_tensor.to(dev)
            xy_tensor.requires_grad_(True)
            u_pred_torch = self.getU(xy_tensor,n)
            u_pred = u_pred_torch.detach().cpu().numpy()
            
            return u_pred
        
    # --------------------------------------------------------------------------------
    # method: loss sum for the energy part
    # --------------------------------------------------------------------------------
    @staticmethod
    def loss_sum(tinput):
        return torch.sum(tinput) / tinput.data.nelement()

    # --------------------------------------------------------------------------------
    # purpose: loss square sum for the boundary part
    # --------------------------------------------------------------------------------
    @staticmethod
    def loss_squared_sum(tinput, target):
        row, column = tinput.shape
        loss = 0
        for j in range(column):
            loss += torch.sum((tinput[:, j] - target[:, j]) ** 2) / tinput[:, j].data.nelement()
        return loss


if __name__ == '__main__':
    # ----------------------------------------------------------------------
    #                   STEP 1: SETUP DOMAIN - COLLECT CLEAN DATABASE
    # ----------------------------------------------------------------------
    seed = 81521
    torch.manual_seed(seed)
    
    dom, boundary_neumann, boundary_dirichlet, wgtintg = des.setup_domain()
    x, y, datatest, ele_info = des.get_datatest()
    # ----------------------------------------------------------------------
    #                   STEP 2: SETUP MODEL
    # ----------------------------------------------------------------------
    
# # for n in range(10,11):
    mat = md.EnergyModel('neohookeanV2', 2, cf.E, cf.nu, cf.C10, cf.D1)
    # mat = md.EnergyModel('neohookean', 2, cf.C10, cf.D1)
    dem = DeepEnergyMethod([cf.D_in, cf.H, cf.D_out], 'simpson', mat, 2)
    # dem.model.load_state_dict(torch.load('Weights/trainedweights10ksv1ls25.pth'))
    # dem = DeepEnergyMethod([cf.D_in, cf.H, cf.D_out], 'simpson', mat, 2)
    # ----------------------------------------------------------------------
    #                   STEP 3: TRAINING MODEL
    # ----------------------------------------------------------------------
    start_time = time.time()
    shape = [cf.Nx, cf.Ny]
    dxdy = [cf.hx, cf.hy]
    # cf.iteration = 5
    # cf.iteration = 10000
    cf.iteration = 10000
    cf.filename_out = "./results/NeoHook_10x1_prob5_simp"
    cf.lr = 0.01
    num_load_steps = 120
    minpotenPINN = np.zeros((num_load_steps+1,1))
    
    xplot = np.linspace(0, cf.Length, cf.num_test_x)
    yplot = np.linspace(0, cf.Height, cf.num_test_y) 
    Xplot, Yplot = np.meshgrid(xplot,yplot)
    
    fpoten = open('MinpotenDEMprb7ls0to120.txt', 'w')
    fpoten = open('MinpotenDEMprb7ls0to120.txt', 'a')
    for n in range(0,num_load_steps+1):    
        print('Load step =',str(n))
        dem.train_model(shape, dxdy, dom, boundary_neumann, boundary_dirichlet, wgtintg, cf.iteration, cf.lr, n)
        end_time = time.time() - start_time
        print("End time: %.5f" % end_time)
        
        z = np.array([0])
        U = dem.evaluate_model(x, y, z, n)
        xdisp = U[:,0]
        ydisp = U[:,1]
        
        
        xdisp = xdisp.reshape(xdisp.shape[0],1)
        ydisp = ydisp.reshape(ydisp.shape[0],1)
        
        
        xdeform = x + xdisp[:,0]
        ydeform = y + ydisp[:,0]
        # converts quad elements into tri elements
        def quads_to_tris(quads):
            tris = [[None for j in range(3)] for i in range(2*(quads.shape[0]))]
            for i in range(len(quads)):
                j = 2*i
                n0 = quads[i,1]
                n1 = quads[i,2]
                n2 = quads[i,3]
                n3 = quads[i,4]
                tris[j][0] = n0-1
                tris[j][1] = n1-1
                tris[j][2] = n2-1
                tris[j + 1][0] = n2-1
                tris[j + 1][1] = n3-1
                tris[j + 1][2] = n0-1
            return tris
        
        # plots a finite element mesh
        def plot_fem_mesh(nodes_x, nodes_y, elements):
            for element in elements:
                x = [nodes_x[element[i]] for i in range(len(element))]
                y = [nodes_y[element[i]] for i in range(len(element))]
                plt.fill(x, y, edgecolor='black', fill=False)



        nodes_x = x + xdisp[:,0]
        nodes_y = y + ydisp[:,0]
        print('shape of node_x')
        print(nodes_x.shape)
        
        elements_all_tris = quads_to_tris(ele_info)
        print('shape of elements_all_tris')
        print(len(elements_all_tris))
        triang = tri.Triangulation(nodes_x,nodes_y, elements_all_tris)
        
        
        f1, ax1 = plt.subplots()    
        tcf = ax1.tricontourf(triang, xdisp[:,0],20,cmap='turbo')
        f1.colorbar(tcf)
        # ax1.tricontour(triang, xdisp[:,0],20,cmap='turbo')
        plt.xlim([0,12])
        plt.ylim([-10,10])
        plt.axis('off')
        filenamef1 = "BiBeamDEMU1Prob7Elem250step" + str(n) + ".pdf"
        f1.savefig(filenamef1,bbox_inches="tight")
        plt.close(f1)
        
        f2, ax2 = plt.subplots()    
        tcf = ax2.tricontourf(triang, ydisp[:,0],20,cmap='turbo')
        f2.colorbar(tcf)
        # ax2.tricontour(triang, ydisp[:,0],20,cmap='turbo')
        plt.xlim([0,12])
        plt.ylim([-10,10])
        plt.axis('off')
        filenamef2 = "BiBeamDEMU2Prob7Elem250step" + str(n) + ".pdf"
        f2.savefig(filenamef2,bbox_inches="tight")
        plt.close(f2)
        
        vertex  = vertexfrmnodecoord(nodes_x,nodes_y,ele_info)
        vertexflat = vertex.flatten().reshape(vertex.shape[0]*8,1)
        xcoord = vertexflat[::2]
        ycoord = vertexflat[1::2]
        f0 = plt.figure(figsize=(3, 2))
        ax = f0.add_subplot(111)
        for ii in range(0,vertex.shape[0]):
            xe1 = vertex[ii,0]
            xe2 = vertex[ii,2]
            xe3 = vertex[ii,4]
            xe4 = vertex[ii,6]
            ye1 = vertex[ii,1]
            ye2 = vertex[ii,3]
            ye3 = vertex[ii,5]
            ye4 = vertex[ii,7]
            plt.plot([xe1,xe2,xe3,xe4,xe1],[ye1,ye2,ye3,ye4,ye1],c='green',linewidth = 0.5)
        # for ii in range(0,vertexedge.shape[0]):
            # xe1 = vertexedge[ii,0]
            # xe2 = vertexedge[ii,2]
            # ye1 = vertexedge[ii,1]
            # ye2 = vertexedge[ii,3]
            
            # plt.arrow((xe1+xe2)*0.5, (ye1+ye2)*0.5, 0.5*n1edge[2*ii,0], 0.5*n2edge[2*ii,0], linewidth = 0.5)
        
        plt.axis('off')
        plt.xlim([0,12])
        plt.ylim([-10,10])
        filenamef0 = "BiBeamDEMdeformedProb7Elem250step" + str(n) + ".pdf"
        f0.savefig(filenamef0,bbox_inches="tight")
        plt.close(f0) 
        
        
         
    print('Success !!!')
        
        
