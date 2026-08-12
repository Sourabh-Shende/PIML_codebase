# -*- coding: utf-8 -*-
"""
Created on Wed Oct 20 15:37:18 2021

@author: shendesc
"""

import numpy as np

def vertexfrminp(filename):    
    
    with open(filename,'r') as f:
        lines = f.readlines()
        for count, line in enumerate(lines):       
            if line.find('*Part') >= 0:
                node_start_line_num =  count + 1 
            elif line.find('*Element,')>=0:
                element_start_line_num = count + 1
        for count, line in enumerate(lines[element_start_line_num:]):       
            if line.find('*N') >= 0:
                element_end_line_num = element_start_line_num + count 
                break
        node_line = element_start_line_num - node_start_line_num
        ele_line = element_end_line_num - element_start_line_num        
        node_info = np.loadtxt(filename, dtype = float, delimiter=',', skiprows=node_start_line_num, max_rows=node_line-1)
        ele_info = np.loadtxt(filename, dtype = float, delimiter=',', skiprows=element_start_line_num, max_rows=ele_line)
        
    f.close()    
    vertex = np.zeros((ele_info.shape[0],8))    
    for ii in range(ele_info.shape[0]):
        node1 = ele_info[ii,1]
        vertex[ii,0:2] = node_info[int(node1)-1,1:3]
        node2 = ele_info[ii,2]
        vertex[ii,2:4] = node_info[int(node2)-1,1:3]
        node3 = ele_info[ii,3]
        vertex[ii,4:6] = node_info[int(node3)-1,1:3]
        node4 = ele_info[ii,4]
        vertex[ii,6:8] = node_info[int(node4)-1,1:3]
    
    return vertex,node_info[:,1:3],ele_info
        
            
        
        
            
            
    