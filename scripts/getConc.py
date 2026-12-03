#!/usr/bin/python3

#qName=( H2O2 CA2 O2 JA glutamate glucosinolate MYC3 MYC2 )
##qSize=( 0.85 0.45 0.25 1.1 0.8 1.15 4.5 7. ) # diameter in nm (or radius in nm, then adjust below
#concMainList=( 40 2   100 500 500 1000000 600 600 ) # base unit: uM mM nM nM nM nM nM nM # uses the same prodWord to fix init conc
#concBGList=(  1  0.1 5   5   10  10      6   6 )

import sys

def getConc(subs=""):
  concDict={ "H2O2":[40,1], "CA2":[2,0.1], "O2":[100,5], "JA":[500,5], "glutamate":[500,10], "glucosinolate":[1000000,10], "MYC3":[600,6], "MYC2":[600,6] }
  try:
    return (':'.join([str(i) for i in reversed(concDict[subs])]))
  except: 
    return ("0:*")

if __name__ == '__main__':
  try:
    print(getConc(sys.argv[1]))
  except:
    print(getConc())
