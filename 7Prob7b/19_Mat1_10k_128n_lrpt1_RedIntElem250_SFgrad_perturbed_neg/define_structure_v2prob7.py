from dem_hyperelasticity.config import *
# from dem_hyperelasticity.Beam2D.config import *
from config_mod_v2prob7 import *
from vertexfrminp import*
from gaussintegrationpoints import*
from tractfreeedgefrminp import* 



def getEquidistantPoints(p1, p2, parts):
    return zip(np.linspace(p1[0], p2[0], parts+1),
               np.linspace(p1[1], p2[1], parts+1))

def sampleEdges(x,edges, nPointsPerEdge):
    r = []
    for e in edges:
        x1 = x[e[0], :]
        x2 = x[e[1], :]
        out = np.asarray(list(getEquidistantPoints(x1, x2, nPointsPerEdge)))
        r.append(out)



    r1 = np.asarray(r)
    r2 = r1.reshape((r1.shape[0] * r1.shape[1], 2))

    return r2
    

def boundaryf():
    n = 500
    # Edges P11
    interface_edgePoints =np.array([[1.0, 0.0], [1.0, 1.0]])
    interface_edges = np.array([[0, 1]])
    pointsP11 = sampleEdges(interface_edgePoints, interface_edges, n)
    valP11 = 20.0*np.ones((pointsP11.shape[0], 1))



    # Edges P21
    interface_edgePoints = np.array([[1.0, 0.0], [1.0, 1.0],[0.0, 0.0], [0.0, 1.0]])
    interface_edges = np.array([[0, 1],[2,3]])
    pointsP21 = sampleEdges(interface_edgePoints, interface_edges, 2*n)
    valP21 = np.zeros((pointsP21.shape[0], 1))



    # Edges P12
    interface_edgePoints = np.array([[0.0, 1.0], [1.0, 1.0],[0.0, 0.0], [1.0, 0.0]])
    interface_edges = np.array([[0, 1],[2,3]])
    pointsP12 = sampleEdges(interface_edgePoints, interface_edges, 2*n)
    valP12 = np.zeros((pointsP12.shape[0], 1))


    # Edges P22
    interface_edgePoints =np.array([[0.0, 1.0], [1.0, 1.0],[0.0, 0.0], [1.0, 0.0]])
    interface_edges = np.array([[0, 1],[2,3]])
    pointsP22 = sampleEdges(interface_edgePoints, interface_edges, 2*n)
    valP22 =  np.zeros((pointsP22.shape[0], 1)) #-10.0*pointsP22[:,0:1]


    return pointsP11,valP11,  pointsP21,valP21, pointsP12,valP12, pointsP22,valP22

def setup_domain():
    vertex,node_info,ele_info  = vertexfrminp(filename)
    xcoord = node_info[:,0]
    ycoord = node_info[:,1]
    x1D = xcoord.flatten()
    y1D = ycoord.flatten()
    xcoordintg, ycoordintg, wgtintg = getIntPts(vertex, numGauss)
    # vertexedge,node_info,ele_info,ele_info_edge,tract_node_list,tract_ele_list  = tractedgefrminp(filename)
    # xcoordintgedge, ycoordintgedge, wgtintgedge,n1edge,n2edge = getTractEdgePts(vertexedge, numGauss)
    vertexflat = vertex.flatten().reshape(vertex.shape[0]*8,1)
    # xcoord = vertexflat[::2]
    # ycoord = vertexflat[1::2]
    f1 = plt.figure(figsize=(3, 2))
    ax = f1.add_subplot(111)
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
    # plt.scatter(xcoord,ycoord,s=10,c='black')
    # plt.scatter(xcoordintg,ycoordintg,s=0.25,c='red')
    
    # for ii in range(0,vertexedge.shape[0]):
        # xe1 = vertexedge[ii,0]
        # xe2 = vertexedge[ii,2]
        # ye1 = vertexedge[ii,1]
        # ye2 = vertexedge[ii,3]
        
        # plt.plot([xe1,xe2],[ye1,ye2],c='blue',linewidth = 1.0)
        # plt.arrow((xe1+xe2)*0.5, (ye1+ye2)*0.5, 0.5*n1edge[2*ii,0], 0.5*n2edge[2*ii,0], width = 0.03)
    # plt.scatter(xcoordintgedge,ycoordintgedge,s=5,c='red',marker='x')
    plt.axis('off')
    
    # dom = np.concatenate((xcoordintg, ycoordintg), axis=1) 
    dom = np.concatenate((np.array([x1D]).T, np.array([y1D]).T), axis=-1)
    vertexedge,node_info,ele_info,ele_info_edge,tract_node_list,tract_ele_list  = tractfreeedgefrminp(filename)
    # xcoordintgedge, ycoordintgedge, wgtintgedge,n1edge,n2edge = getTractEdgePts(vertexedge, numGauss)
    vertex,node_info,ele_info  = vertexfrminp(filename)
    
    print('dom shape = ')
    print(dom.shape)
    # ------------------------------------ BOUNDARY ----------------------------------------
    m = -np.cos(ang_rot)/np.sin(ang_rot)
    c = Length*np.sin(ang_rot) - Length*m*np.cos(ang_rot)
    # Left boundary condition (Dirichlet BC)
    bcl_u_pts_idx = np.where(np.abs(dom[:, 1] - m*dom[:, 0]) <= 0.05)
    bcl_u_pts = dom[bcl_u_pts_idx, :][0]
    bcl_u = np.ones(np.shape(bcl_u_pts)) * [known_left_ux, known_left_uy]

    # Right boundary condition (Neumann BC)
    bcr_t_pts_idx = np.where(np.abs(dom[:, 1] - m*dom[:, 0]- c) <= 0.05)
    bcr_t_pts = dom[bcr_t_pts_idx, :][0]
    bcr_t = np.ones(np.shape(bcr_t_pts)) * [known_right_tx, known_right_ty]
    
    # Right boundary condition (Neumann BC)
    bcl_t_pts_idx = np.where(dom[:, 0] == x_min)
    bcl_t_pts = dom[bcl_t_pts_idx, :][0]
    bcl_t = np.ones(np.shape(bcl_t_pts)) * [known_left_tx, known_left_ty]

    
    # for ii in range(0,vertexedge.shape[0]):
        # xe1 = vertexedge[ii,0]
        # xe2 = vertexedge[ii,2]
        # ye1 = vertexedge[ii,1]
        # ye2 = vertexedge[ii,3]
        
        # plt.arrow((xe1+xe2)*0.5, (ye1+ye2)*0.5, 0.5*n1edge[ii,0], 0.5*n2edge[ii,0], linewidth = 0.5)
    # plt.scatter(xcoordintgedge,ycoordintgedge,s=.000005,c='red',marker='x')  
    f1.savefig("Prob7Setup.pdf",bbox_inches="tight")    
    # exit()
    
    
    
    pointsP11, valP11, pointsP21, valP21, pointsP12, valP12, pointsP22, valP22 = boundaryf()
    
    
    
    boundary = {
        'coordsP11': pointsP11,
        'valP11': valP11,

        'coordsP21': pointsP21,
        'valP21': valP21,

        'coordsP12': pointsP12,
        'valP12': valP12,

        'coordsP22': pointsP22,
        'valP22': valP22,
    }
    
    boundary_neumann = {
        # condition on the right
        "neumann_1": {
            "coord": bcr_t_pts,
            "known_value": bcr_t,
            "penalty": bc_right_penalty,
            "bcpPoints": boundary
        }
        # # condition on the left
        # "neumann_2": {
            # "coord": bcl_t_pts,
            # "known_value": bcl_t,
            # "penalty": bc_left_penalty
        # }
        # adding more boundary condition here ...
    }
    boundary_dirichlet = {
        # condition on the left
        "dirichlet_1": {
            "coord": bcl_u_pts,
            "known_value": bcl_u,
            "penalty": bc_left_penalty
        }
        # adding more boundary condition here ...
    }
    return dom, boundary_neumann, boundary_dirichlet, wgtintg


# -----------------------------------------------------------------------------------------------------
# prepare inputs for testing the model
# -----------------------------------------------------------------------------------------------------
def get_datatest(Nx=num_test_x, Ny=num_test_y):
    vertex,node_info,ele_info  = vertexfrminp(filename)
    xcoord = node_info[:,0]
    ycoord = node_info[:,1]
    data_test = np.concatenate(
        (np.array([xcoord.flatten()]).T, np.array([ycoord.flatten()]).T), axis=1)
    print(data_test.shape)
    return xcoord, ycoord, data_test,ele_info


# ------------------------------------
# Author: minh.nguyen@ikm.uni-hannover.de
# Initial date: 09.09.2019
# an additional functionality : get interior points without taking boundary points
# ------------------------------------
def setup_domain_v2(interData=False):
    Nx_temp, Ny_temp = 2000, 500
    x_dom = x_min, Length, Nx_temp
    y_dom = y_min, Height, Ny_temp
    # create points
    lin_x = np.linspace(x_dom[0], x_dom[1], x_dom[2])
    lin_y = np.linspace(y_dom[0], y_dom[1], y_dom[2])
    dom = np.zeros((Nx_temp * Ny_temp, 2))
    c = 0
    for x in np.nditer(lin_x):
        tb = y_dom[2] * c
        te = tb + y_dom[2]
        c += 1
        dom[tb:te, 0] = x
        dom[tb:te, 1] = lin_y
    print(dom.shape)
    np.meshgrid(lin_x, lin_y)
    fig = plt.figure(figsize=(30, 1))
    ax = fig.add_subplot(111)
    ax.scatter(dom[:, 0], dom[:, 1], s=0.005, facecolor='blue')
    ax.set_xlabel('X', fontsize=3)
    ax.set_ylabel('Y', fontsize=3)
    ax.tick_params(labelsize=4)
    # ------------------------------------ BOUNDARY ----------------------------------------
    # Left boundary condition (Dirichlet BC)
    bcl_u_pts_idx = np.where(dom[:, 0] == x_min)
    bcl_u_pts = dom[bcl_u_pts_idx, :][0]
    bcl_u = np.ones(np.shape(bcl_u_pts)) * [known_left_ux, known_left_uy]

    # Right boundary condition (Neumann BC)
    bcr_t_pts_idx = np.where(dom[:, 0] == Length)
    bcr_t_pts = dom[bcr_t_pts_idx, :][0]
    bcr_t = np.ones(np.shape(bcr_t_pts)) * [known_right_tx, known_right_ty]

    ax.scatter(dom[:, 0], dom[:, 1], s=0.005, facecolor='blue')
    ax.scatter(bcl_u_pts[:, 0], bcl_u_pts[:, 1], s=0.5, facecolor='red')
    ax.scatter(bcr_t_pts[:, 0], bcr_t_pts[:, 1], s=0.5, facecolor='green')
    plt.show()
    if interData == 1:
        x_dom = x_min, Length, Nx
        y_dom = y_min, Height, Ny
        # create points
        lin_x = np.linspace(x_dom[0], x_dom[1], x_dom[2])
        lin_y = np.linspace(y_dom[0], y_dom[1], y_dom[2])
        dom = np.zeros((Nx * Ny, 2))
        c = 0
        for x in np.nditer(lin_x):
            tb = y_dom[2] * c
            te = tb + y_dom[2]
            c += 1
            dom[tb:te, 0] = x
            dom[tb:te, 1] = lin_y
        id1 = np.where((dom[:, 1] > y_min))
        dom = dom[id1, :][0]
        id2 = np.where((dom[:, 1] < Height))
        dom = dom[id2, :][0]
        id3 = np.where((dom[:, 0] > x_min))
        dom = dom[id3, :][0]
        id4 = np.where((dom[:, 0] < Length))
        dom = dom[id4, :][0]
        fig = plt.figure(figsize=(30, 1))
        ax = fig.add_subplot(111)
        ax.scatter(dom[:, 0], dom[:, 1], s=0.005, facecolor='blue')
        plt.show()
    # exit()
    boundary_neumann = {
        # condition on the right
        "neumann_1": {
            "coord": bcr_t_pts,
            "known_value": bcr_t,
            "penalty": bc_right_penalty
        }
        # adding more boundary condition here ...
    }
    boundary_dirichlet = {
        # condition on the left
        "dirichlet_1": {
            "coord": bcl_u_pts,
            "known_value": bcl_u,
            "penalty": bc_left_penalty
        }
        # adding more boundary condition here ...
    }
    return dom, boundary_neumann, boundary_dirichlet

def get_datatest_v2(Nx=num_test_x, Ny=num_test_y, interData=False):
    x_dom_test = x_min, Length, Nx
    y_dom_test = y_min, Height, Ny
    # create points
    x_space = np.linspace(x_dom_test[0], x_dom_test[1], x_dom_test[2])
    y_space = np.linspace(y_dom_test[0], y_dom_test[1], y_dom_test[2])
    xGrid, yGrid = np.meshgrid(x_space, y_space)
    data_test = np.concatenate(
        (np.array([xGrid.flatten()]).T, np.array([yGrid.flatten()]).T), axis=1)
    if interData == 1:
        id1 = np.where((data_test[:, 1] > y_min))
        data_test = data_test[id1, :][0]
        id2 = np.where((data_test[:, 1] < Height))
        data_test = data_test[id2, :][0]
        id3 = np.where((data_test[:, 0] > x_min))
        data_test = data_test[id3, :][0]
        id4 = np.where((data_test[:, 0] < Length))
        data_test = data_test[id4, :][0]
        fig = plt.figure(figsize=(30, 1))
        ax = fig.add_subplot(111)
        ax.scatter(data_test[:, 0], data_test[:, 1], s=0.005, facecolor='blue')
        plt.show()
        return x_space[1:-1], y_space[1:-1], data_test
    fig = plt.figure(figsize=(30, 1))
    ax = fig.add_subplot(111)
    ax.scatter(data_test[:, 0], data_test[:, 1], s=0.005, facecolor='blue')
    plt.show()
    return x_space, y_space, data_test

if __name__ == '__main__':
    setup_domain()
