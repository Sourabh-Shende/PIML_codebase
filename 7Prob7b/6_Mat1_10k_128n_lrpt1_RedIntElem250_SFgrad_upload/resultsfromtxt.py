# -*- coding: utf-8 -*-
"""
Created on Fri Aug 19 14:22:06 2022

@author: mesou
"""

import numpy as np
import matplotlib.pyplot as plt

def resultsfromtxt(filename):
    with open(filename) as file:
        lines = file.readlines()        
     
    data = lines
    deflection = np.zeros((len(data),1))    
    for ii in range(len(data)):    
        deflection[ii]  = float(data[ii])
            
    return deflection

    
    