# -*- coding: utf-8 -*-
"""
Created on Wed Oct 20 15:37:18 2021

@author: shendesc
"""

import numpy as np

def vertexfrmnodecoord(nodes_x,nodes_y,ele_info):  
    vertex = np.zeros((ele_info.shape[0],8)) 
    for ii in range(ele_info.shape[0]):
        node1 = ele_info[ii,1]
        vertex[ii,0] = nodes_x[int(node1)-1]
        vertex[ii,1] = nodes_y[int(node1)-1]
        node2 = ele_info[ii,2]
        vertex[ii,2] = nodes_x[int(node2)-1]
        vertex[ii,3] = nodes_y[int(node2)-1]
        node3 = ele_info[ii,3]
        vertex[ii,4] = nodes_x[int(node3)-1]
        vertex[ii,5] = nodes_y[int(node3)-1]
        node4 = ele_info[ii,4]
        vertex[ii,6] = nodes_x[int(node4)-1]
        vertex[ii,7] = nodes_y[int(node4)-1]
    
    return vertex
        
            
        
        
            
            
    