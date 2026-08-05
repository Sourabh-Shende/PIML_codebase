import numpy as np
#from geomdl import NURBS
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
import matplotlib.patches as mpatches

def getIntPts(vertex, numGauss):
    '''
    Generate quadrature points inside the domain
    Input: numElemU - number of subdivisions in the u 
               direction in the parameter space
           numGauss - number of Gauss quadrature points for each subdivision
    Output: xPhys, wgtPhy - arrays containing the x coordinate
                                of the points and the corresponding weights
    '''
    # Allocate quadPts array
    numElems = vertex.shape[0]
    quadPts = np.zeros((numElems*numGauss**2, 3))        
   
    # Get the Gauss points on the reference interval [-1,1]
    gp, gw = np.polynomial.legendre.leggauss(numGauss)
    
    
    #get the Gauss weights on the reference element [-1, 1]x[-1,1]
    gpWeightU, gpWeightV = np.meshgrid(gw, gw)
    gpWeightUV = np.array(gpWeightU.flatten()*gpWeightV.flatten())        
    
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
        
        dpsi = np.array([dpsi1dzeta,dpsi2dzeta,dpsi3dzeta,dpsi4dzeta,dpsi1deta,dpsi2deta,dpsi3deta,dpsi4deta])
        return dpsi
    
    def jacobian_ele(dpsi,vertex):
        vertex_mat = vertex.reshape(4,2)
        dpsi_mat = dpsi.reshape(2,4)
        J  = np.matmul(dpsi_mat,vertex_mat)
        detJ = abs(np.linalg.det(J))
        return J, detJ
            
    
    
           
    #generate points for each element
    indexPt = 0
    for iElem in range(numElems):            
        gpParamU = gp
        gpParamV = gp
        gpParamUg, gpParamVg = np.meshgrid(gpParamU, gpParamV)
        gpParamUV = np.array([gpParamUg.flatten(), gpParamVg.flatten()])
        
        #Jacobian of the transformation from the reference element [-1,1]                      
        
        vertex_mat = vertex[iElem,:].reshape(4,2)
        for iPt in range(numGauss**2):
            psi = shape_funct(gpParamUV[:,iPt][0],gpParamUV[:,iPt][1])                
            physPtX,physPtY = np.matmul(psi,vertex_mat)
            dpsi = shape_funct_derivatives(gpParamUV[:,iPt][0],gpParamUV[:,iPt][1])
            scaleFac = jacobian_ele(dpsi,vertex[iElem,:])[1]
            quadPts[indexPt, 0] = physPtX
            quadPts[indexPt, 1] = physPtY
            quadPts[indexPt, 2] = scaleFac * gpWeightUV[iPt]
            indexPt = indexPt + 1
    
                        
    xPhys = quadPts[:, 0:1]
    yPhys = quadPts[:, 1:2]
    wgtPhys = quadPts[:, 2:3]

    return xPhys, yPhys, wgtPhys


def getGradIntPts(vertex, numGauss, dof, u_pred_mat):
    '''
    Generate quadrature points inside the domain
    Input: numElemU - number of subdivisions in the u 
               direction in the parameter space
           numGauss - number of Gauss quadrature points for each subdivision
    Output: xPhys, wgtPhy - arrays containing the x coordinate
                                of the points and the corresponding weights
    '''
    # Allocate quadPts array
    numElems = vertex.shape[0]
    grad_u = np.zeros((numElems*numGauss**2, 6))        
   
    # Get the Gauss points on the reference interval [-1,1]
    gp, gw = np.polynomial.legendre.leggauss(numGauss)
    
    
    #get the Gauss weights on the reference element [-1, 1]x[-1,1]
    gpWeightU, gpWeightV = np.meshgrid(gw, gw)
    gpWeightUV = np.array(gpWeightU.flatten()*gpWeightV.flatten())        
    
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
        
        dpsi = np.array([dpsi1dzeta,dpsi2dzeta,dpsi3dzeta,dpsi4dzeta,dpsi1deta,dpsi2deta,dpsi3deta,dpsi4deta])
        return dpsi
    
    def jacobian_ele(dpsi,vertex):
        vertex_mat = vertex.reshape(4,2)
        dpsi_mat = dpsi.reshape(2,4)
        J  = np.matmul(dpsi_mat,vertex_mat)
        detJ = abs(np.linalg.det(J))
        J_inv  = np.linalg.inv(J)
        return J, detJ, J_inv
            
    
    
           
    #generate points for each element
    indexPt = 0
    for iElem in range(numElems):            
        gpParamU = gp
        gpParamV = gp
        gpParamUg, gpParamVg = np.meshgrid(gpParamU, gpParamV)
        gpParamUV = np.array([gpParamUg.flatten(), gpParamVg.flatten()])
        
        #Jacobian of the transformation from the reference element [-1,1]                      
        
        vertex_mat = vertex[iElem,:].reshape(4,2)
        for iPt in range(numGauss**2):
            psi = shape_funct(gpParamUV[:,iPt][0],gpParamUV[:,iPt][1])                
            physPtX,physPtY = np.matmul(psi,vertex_mat)
            dpsi = shape_funct_derivatives(gpParamUV[:,iPt][0],gpParamUV[:,iPt][1])            
            dpsi_mat = np.reshape(dpsi,(2,4))
            J_inv = jacobian_ele(dpsi,vertex[iElem,:])[2]
            # print('shape of J_inv = ',str(J_inv.shape))
            # print('shape of dpsi_mat = ',str(dpsi_mat.shape))
            J_inv_x_dpsi = np.matmul(J_inv,dpsi_mat)
            u_elem_mat = np.reshape(u_pred_mat[iElem,:],(4,dof))
            grad_u_mat = np.matmul(J_inv_x_dpsi,u_elem_mat)
            grad_u[indexPt,0] = grad_u_mat[0,0]
            grad_u[indexPt,1] = grad_u_mat[0,1]
            grad_u[indexPt,2] = grad_u_mat[1,0]
            grad_u[indexPt,3] = grad_u_mat[1,1]
            indexPt = indexPt + 1

    return grad_u




def getQuadEdgePts(numElem, numGauss, orient,angRot):
    '''
    Generate points on the boundary edge given by orient
    Input: numElem - number of number of subdivisions (in the v direction)
           numGauss - number of Gauss points per subdivision
           orient - edge orientation in parameter space: 1 is down (v=0), 
                    2 is left (u=1), 3 is top (v=1), 4 is right (u=0)
    Output: xBnd, yBnd, wgtBnd - coordinates of the boundary in the physical
                                 space and the corresponding weights
            xNorm, yNorm  - x and y component of the outer normal vector
    '''
    #allocate quadPts array
    quadPts = np.zeros((numElem*numGauss, 5))
    
    #get the Gauss points on the reference interval [-1,1]
    gp, gw = np.polynomial.legendre.leggauss(numGauss)        
    
    #generate the knots on the interval [0,1]
    lengthx = 1
    widthy = 1
    # edgePar = np.linspace(0, 1, numElem+1)            
    edgePar = np.linspace(0, lengthx, numElem+1)
    #generate points for each element
    indexPt = 0
    for iE in range(numElem):                
            edgeMin = edgePar[iE]
            edgeMax = edgePar[iE+1]
            if orient==1:
                gpParamU = (edgeMax-edgeMin)/2*gp+(edgeMax+edgeMin)/2
                gpParamV = np.zeros_like(gp)  
                gpParamURot   = np.cos(angRot)*gpParamU - np.sin(angRot)*gpParamV  # "anticloclwise"
                gpParamVRot   = np.sin(angRot)*gpParamU + np.cos(angRot)*gpParamV                      
            elif orient==2:
                gpParamU = np.ones_like(gp)*lengthx
                gpParamV = (edgeMax-edgeMin)/2*gp+(edgeMax+edgeMin)/2
                gpParamURot   = np.cos(angRot)*gpParamU - np.sin(angRot)*gpParamV  # "anticloclwise"
                gpParamVRot   = np.sin(angRot)*gpParamU + np.cos(angRot)*gpParamV                      
            elif orient==3:
                gpParamU = (edgeMax-edgeMin)/2*gp+(edgeMax+edgeMin)/2
                gpParamV = np.ones_like(gp)*widthy   
                gpParamURot   = np.cos(angRot)*gpParamU - np.sin(angRot)*gpParamV  # "anticloclwise"
                gpParamVRot   = np.sin(angRot)*gpParamU + np.cos(angRot)*gpParamV                      
            elif orient==4:
                gpParamU = np.zeros_like(gp)
                gpParamV = (edgeMax-edgeMin)/2*gp+(edgeMax+edgeMin)/2
                gpParamURot   = np.cos(angRot)*gpParamU - np.sin(angRot)*gpParamV  # "anticloclwise"
                gpParamVRot   = np.sin(angRot)*gpParamU + np.cos(angRot)*gpParamV                      
            else:
                raise Exception('Wrong orientation given')
                    
            # gpParamUV = np.array([gpParamU.flatten(), gpParamV.flatten()])
            gpParamUV = np.array([gpParamURot.flatten(), gpParamVRot.flatten()])
            
            #Jacobian of the transformation from the reference element [-1,1]
            scaleFac = (edgeMax-edgeMin)/2
            
            #map the points to the physical space
            for iPt in range(numGauss):
                physPtX = gpParamUV[0, iPt]
                physPtY = gpParamUV[1, iPt]
                if orient==1:                                                
                    normX = np.sin(angRot)
                    normY = -np.cos(angRot)
                elif orient==2:
                    normX = -np.cos(angRot)
                    normY = -np.sin(angRot)
                elif orient==3:
                    normX = -np.sin(angRot)
                    normY = np.cos(angRot)
                elif orient==4:
                    normX = np.cos(angRot)
                    normY = np.sin(angRot)
                else:
                    raise Exception('Wrong orientation given')
                    
                JacobEdge = np.sqrt(normX**2+normY**2)
                normX = normX/JacobEdge
                normY = normY/JacobEdge
    
                quadPts[indexPt, 0] = physPtX
                quadPts[indexPt, 1] = physPtY
                quadPts[indexPt, 2] = normX
                quadPts[indexPt, 3] = normY
                quadPts[indexPt, 4] = scaleFac * JacobEdge * gw[iPt]
                indexPt = indexPt + 1
                        
    xPhys = quadPts[:, 0:1]
    yPhys = quadPts[:, 1:2]
    xNorm = quadPts[:, 2:3]
    yNorm = quadPts[:, 3:4]
    wgtPhys = quadPts[:, 4:5]        
    
    return xPhys, yPhys, xNorm, yNorm, wgtPhys


def getTractEdgePts(vertex, numGauss):
    '''
    Generate points on the boundary edge given by orient
    Input: numElem - number of number of subdivisions (in the v direction)
           numGauss - number of Gauss points per subdivision
           orient - edge orientation in parameter space: 1 is down (v=0), 
                    2 is left (u=1), 3 is top (v=1), 4 is right (u=0)
    Output: xBnd, yBnd, wgtBnd - coordinates of the boundary in the physical
                                 space and the corresponding weights
            xNorm, yNorm  - x and y component of the outer normal vector
    '''
    numElem = vertex.shape[0]
    
    #allocate quadPts array
    quadPts = np.zeros((numElem*numGauss, 5))
    
    #get the Gauss points on the reference interval [-1,1]
    gp, gw = np.polynomial.legendre.leggauss(numGauss)        
    indexPt = 0
    for iE in range(numElem):                
            edgeLen = np.sqrt((vertex[iE,2]-vertex[iE,0])**2 + (vertex[iE,3]-vertex[iE,1])**2)            
            gpParamU = (vertex[iE,2]-vertex[iE,0])/2*gp+ vertex[iE,0]+(vertex[iE,2]-vertex[iE,0])/2
            gpParamV = (vertex[iE,3]-vertex[iE,1])/2*gp+ vertex[iE,1]+(vertex[iE,3]-vertex[iE,1])/2
            gpParamUV = np.array([gpParamU.flatten(), gpParamV.flatten()])
            
            #Jacobian of the transformation from the reference element [-1,1]
            scaleFac = (edgeLen)/2
            
            #map the points to the physical space
            for iPt in range(numGauss):
                physPtX = gpParamUV[0, iPt]
                physPtY = gpParamUV[1, iPt]
                quadPts[indexPt, 0] = physPtX
                quadPts[indexPt, 1] = physPtY
                quadPts[indexPt, 2] = scaleFac * gw[iPt]
                quadPts[indexPt, 3] = (vertex[iE,3]-vertex[iE,1])/edgeLen
                quadPts[indexPt, 4] = (vertex[iE,0]-vertex[iE,2])/edgeLen
                indexPt = indexPt + 1
                        
    xPhys = quadPts[:, 0:1]
    yPhys = quadPts[:, 1:2]
    wgtPhys = quadPts[:, 2:3]
    n1 = quadPts[:, 3:4]
    n2 = quadPts[:, 4:5]    
    
    return xPhys, yPhys, wgtPhys, n1, n2