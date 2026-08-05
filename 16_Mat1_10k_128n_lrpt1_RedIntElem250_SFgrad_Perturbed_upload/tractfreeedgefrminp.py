# -*- coding: utf-8 -*-
"""
Created on Wed Oct 20 15:37:18 2021

@author: shendesc
"""

import numpy as np
import re

def tractfreeedgefrminp(filename):    
    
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
        node_info = np.loadtxt(filename, dtype = float, delimiter=',', skiprows=node_start_line_num, max_rows=node_line-1)
        ele_line = element_end_line_num - element_start_line_num
        ele_info = np.loadtxt(filename, dtype = float, delimiter=',', skiprows=element_start_line_num, max_rows=ele_line)
        for count, line in enumerate(lines[element_end_line_num:]):       
            if line.find('*Nset, nset=Tractionfreebc') >= 0:
                tractnodeset_start_line_num = element_end_line_num + count +1
                # print(tractnodeset_start_line_num)
                break
        for count, line in enumerate(lines[tractnodeset_start_line_num:]):
            if line.find('*Elset, elset=Tractionfreebc') >= 0:
                tractnodeset_end_line_num = tractnodeset_start_line_num + count
                # print(tractnodeset_end_line_num)
                break  
        tracteleset_start_line_num = tractnodeset_end_line_num + 1
        for count, line in enumerate(lines[tracteleset_start_line_num:]):
            if line.find('*End Assembly') >= 0:
                tracteleset_end_line_num = tracteleset_start_line_num + count
                # print(tracteleset_end_line_num)
                break  
        tract_node_list = []
        testedgenode_array = []
        for count, line in enumerate(lines[tractnodeset_start_line_num:tractnodeset_end_line_num]):
            testedgenode_array.append(line)
        for ii in range(np.array(testedgenode_array).shape[0]):
            temp1 = testedgenode_array[ii].replace("\n","")
            temp2 = temp1.replace(" ","")
            temp3 = np.array([int(i) for i in temp2.split(',')])
            tract_node_list = np.append(tract_node_list,temp3)
        
        tract_ele_list = []
        testedgeele_array = []
        for count, line in enumerate(lines[tracteleset_start_line_num:tracteleset_end_line_num]):
            testedgeele_array.append(line)
        for ii in range(np.array(testedgeele_array).shape[0]):
            temp1 = testedgeele_array[ii].replace("\n","")
            temp2 = temp1.replace(" ","")
            temp3 = np.array([int(i) for i in temp2.split(',')])
            tract_ele_list = np.append(tract_ele_list,temp3)
        
        
            
        tractedgeele_info = np.zeros((tract_ele_list.shape[0],3),dtype='int')
        for ii in range(tract_ele_list.shape[0]):
            tractedgeele_info[ii,0] = ii+1
            node2cons = ele_info[int(tract_ele_list[ii])-1,1:]
            nodbol = np.isin(node2cons, tract_node_list)
            # print('nodbol = ')
            # print(nodbol)
            ic = 1
            nc = np.zeros((2,1))
            for nn in range(nodbol.shape[0]):
                if nodbol[nn] == True: 
                    nc[ic-1,0] = nn
                    tractedgeele_info[ii,ic] = node2cons[nn]
                    ic = ic + 1
                if ic == 3:
                    if nc[0,0] == 0 and nc[1,0] == 3:
                        # print('issue')
                        temp1 =  tractedgeele_info[ii,1]
                        temp2 =  tractedgeele_info[ii,2]
                        tractedgeele_info[ii,1] = temp2
                        tractedgeele_info[ii,2] = temp1
                    break
        
    f.close()    
    vertex = np.zeros((tractedgeele_info.shape[0],4))    
    for ii in range(tractedgeele_info.shape[0]):
        node1 = tractedgeele_info[ii,1]
        vertex[ii,0:2] = node_info[int(node1)-1,1:3]
        node2 = tractedgeele_info[ii,2]
        vertex[ii,2:4] = node_info[int(node2)-1,1:3]
        # if node_info[int(tractedgeele_info[ii,1])-1,1] >= node_info[int(tractedgeele_info[ii,2])-1,1]:            
            # node1 = tractedgeele_info[ii,1]
            # vertex[ii,0:2] = node_info[int(node1)-1,1:3]
            # node2 = tractedgeele_info[ii,2]
            # vertex[ii,2:4] = node_info[int(node2)-1,1:3]
        # else:
            # node1 = tractedgeele_info[ii,2]
            # vertex[ii,0:2] = node_info[int(node1)-1,1:3]
            # node2 = tractedgeele_info[ii,1]
            # vertex[ii,2:4] = node_info[int(node2)-1,1:3]
        
    
    return vertex,node_info[:,1:3],ele_info,tractedgeele_info,tract_node_list,tract_ele_list
        
            
        
        
            
            
    