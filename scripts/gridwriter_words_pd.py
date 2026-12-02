#!/usr/bin/python

import sys
import os
from copy import deepcopy

#usage gridwriter.py instructionFile name

class Cell:
  type=99
  length=10
  lC=5
  lT=0
  number=1000
  initConc=0.
  nVacY=0
  nVacX=0
  xVacs=[]
  yVacs=[]
  offset=0
  def __init__(self,ic):
    self.initConc = ic

def main():
  TOO_SMALL = 0.000000000000001
  concRefType = 0
  firstCellID = 10
  noSideWall = 0
  includeWall = 1
  adjustIntersections = 1
  removeFakeWalls = 1
  noFlux = 0
  timeStep="TSTEP"
  stopTime="STOP"
  measureTime="MTIME"
  wallPixelSize = 0
  wallInitConc = 1.
  initConcDefault = 10.
  PinDefault = 20. 
  PbgDefault = 1. 
  Qdefault = 0. 
  Dcyto = 300
  Dwall = 44
  infile=open(sys.argv[1],'r')
  #pixelSize
  #lengthReal
  start=1
  for line in infile:
    ll=line.split()
    if ll[0] == "pixel":
      pixelSize=float(ll[1])
      if wallPixelSize:  
        print "WARNING. Parameter wallPixelSize reset to pixelSize if that one is defined after this one."
      wallPixelSize=pixelSize
    elif ll[0] == "PinDefault":
      PinDefault=float(ll[1])
    elif ll[0] == "PbgDefault":
      PbgDefault=float(ll[1])
    elif ll[0] == "Qdefault":
      try: 
        Qdefault=float(ll[1])
      except:
        Qdefault=ll[1]
        print "Qdefault value not a float: %s" % Qdefault
    elif ll[0] == "wall":
      wallPixelSize=float(ll[1])
    elif ll[0] == "length":
      lengthReal=float(ll[1])
    elif ll[0] == "adjustIntersections":
      adjustIntersections=int(ll[1])
    elif ll[0] == "removeFakeWalls":
      removeFakeWalls=int(ll[1])
    elif ll[0] == "initConc":
      try:
        initConcDefault=float(ll[1])
        print initConcDefault, "initConc"
      except:
        initConcDefault=ll[1]
        print initConcDefault, "initConc; this value is incompatible with concRefType"
    elif ll[0] == "concRefType":
      concRefType=int(ll[1])
      print concRefType, "concRefType"
    elif ll[0] == "noSideWall":
      noSideWall=int(ll[1])
      print "No side walls"
    elif ll[0] == "includeWall":
      includeWall=int(ll[1])
    elif ll[0] == "noFlux":
      noFlux=int(ll[1])
    elif ll[0] == "timeStep":
      timeStep = ll[1]
    elif ll[0] == "stopTime":
      stopTime = ll[1]
    elif ll[0] == "measureTime":
      measureTime = ll[1]
    elif ll[0] == "wallInitConc":
      wallInitConc=float(ll[1])
    elif ll[0] == "Dcyto":
      Dcyto = float(ll[1])
    elif ll[0] == "Dwall":
      Dwall = float(ll[1])
    elif ll[0] == "file":
      if start:
        yPixels=int(lengthReal/pixelSize + 0.01)
        xPixels=2
        grid=[]
        grid.append([0]*yPixels)
        grid.append([1]*yPixels)
        iConc=[]
        iConc.append([0.]*yPixels)
        iConc.append([wallInitConc]*yPixels)
        #typeList=[]
        typeDict={}
        start = 0
      if ll[1] == "w":
        newXPixels = int(float(ll[2])/pixelSize + 0.4999)
        if not includeWall:
          newXPixels += 1
        xPixels += newXPixels
        for i in range(newXPixels-1):
          grid.append(['x']*yPixels)
          iConc.append(['x']*yPixels)
        grid.append([1]*yPixels)
        iConc.append([wallInitConc]*yPixels)
        cells=[]
        iCell = 0
        for i in range(2, len(ll)):
          if ll[i] == "cell":
            iCell += 1
            cells.append(Cell(initConcDefault))
          elif ll[i] == "t" or ll[i] == "type":
            cells[-1].type=int(ll[i+1])
            if adjustIntersections:
              if cells[-1].type < firstCellID:
                print "WARNING! Illegal number for cell type. Cell types should be >= "+str(firstCellID)
            #typeList.append([cells[-1].type, 20, 1, 1, 1, 1,0,0])
            #typeList.append([cells[-1].type, PinDefault, PbgDefault, PbgDefault, PbgDefault, PbgDefault,0,0,Qdefault,Qdefault,Qdefault,Qdefault])
            currentType = cells[-1].type 
            if currentType not in typeDict:
              typeDict[cells[-1].type] = [cells[-1].type,  PinDefault, PbgDefault, PbgDefault, PbgDefault, PbgDefault,0,0,Qdefault,Qdefault,Qdefault,Qdefault] # type as first item of the list to maintain numbers of other items.
          elif ll[i] == "Pall":
            try: 
              #typeList[-1][1]=float(ll[i+1])
              typeDict[currentType][1]=float(ll[i+1])
            except:
              typeDict[currentType][1]=ll[i+1]
              #typeList[-1][1]=ll[i+1]
              print "Pin value not a float: %s" % typeDict[currentType][1] 
            #typeList[-1][1]=float(ll[i+1])
            try: 
              #typeList[-1][2]=float(ll[i+1])
              typeDict[currentType][2]=float(ll[i+1])
            except:
              typeDict[currentType][2]=ll[i+1]
              print "PN value not a float: %s" % typeDict[currentType][2] 
            #typeList[-1][2]=float(ll[i+1])
            try: 
              typeDict[currentType][3]=float(ll[i+1])
            except:
              typeDict[currentType][3]=ll[i+1]
              print "PE value not a float: %s" % typeDict[currentType][3] 
            #typeList[-1][3]=float(ll[i+1])
            try: 
              typeDict[currentType][4]=float(ll[i+1])
            except:
              typeDict[currentType][4]=ll[i+1]
              print "PS value not a float: %s" % typeDict[currentType][4]
            #typeList[-1][4]=float(ll[i+1])
            try: 
              typeDict[currentType][5]=float(ll[i+1])
            except:
              typeDict[currentType][5]=ll[i+1]
              print "PW value not a float: %s" % typeDict[currentType][5] 
            #typeList[-1][5]=float(ll[i+1])
          elif ll[i] == "Pin" or ll[i] == "influx":
            try: 
              typeDict[currentType][1]=float(ll[i+1])
            except:
              typeDict[currentType][1]=ll[i+1]
              print "Pin value not a float: %s" % typeDict[currentType][1] 
          elif ll[i] == "PN" or ll[i] == "north":
            try: 
              typeDict[currentType][2]=float(ll[i+1])
            except:
              typeDict[currentType][2]=ll[i+1]
              print "PN value not a float: %s" % typeDict[currentType][2] 
          elif ll[i] == "PE" or ll[i] == "east":
            try: 
              typeDict[currentType][3]=float(ll[i+1])
            except:
              typeDict[currentType][3]=ll[i+1]
              print "PE value not a float: %s" % typeDict[currentType][3] 
          elif ll[i] == "PS" or ll[i] == "south":
            try: 
              typeDict[currentType][4]=float(ll[i+1])
            except:
              typeDict[currentType][4]=ll[i+1]
              print "PS value not a float: %s" % typeDict[currentType][4]
          elif ll[i] == "PW" or ll[i] == "west":
            try: 
              typeDict[currentType][5]=float(ll[i+1])
            except:
              typeDict[currentType][5]=ll[i+1]
              print "PW value not a float: %s" % typeDict[currentType][5] 
          elif ll[i] == "prod" or ll[i] == "production":
            try: 
              typeDict[currentType][6]=float(ll[i+1])
            except:
              typeDict[currentType][6]=ll[i+1]
              print "Prod value not a float: %s" % typeDict[currentType][6] 
          elif ll[i] == "d" or ll[i] == "decay":
            try: 
              typeDict[currentType][7]=float(ll[i+1])
            except:
              typeDict[currentType][7]=ll[i+1]
              print "Decay value not a float: %s" % typeDict[currentType][7] 
          elif ll[i] == "Qall":
            try: 
              typeDict[currentType][8]=float(ll[i+1])
            except:
              typeDict[currentType][8]=ll[i+1]
              print "QN value not a float: %s" % typeDict[currentType][8] 
            try: 
              typeDict[currentType][9]=float(ll[i+1])
            except:
              typeDict[currentType][9]=ll[i+1]
              print "QE value not a float: %s" % typeDict[currentType][9] 
            try: 
              typeDict[currentType][10]=float(ll[i+1])
            except:
              typeDict[currentType][10]=ll[i+1]
              print "QS value not a float: %s" % typeDict[currentType][10] 
            try: 
              typeDict[currentType][11]=float(ll[i+1])
            except:
              typeDict[currentType][11]=ll[i+1]
              print "QW value not a float: %s" % typeDict[currentType][11] 
          elif ll[i] == "QN":
            try: 
              typeDict[currentType][8]=float(ll[i+1])
            except:
              typeDict[currentType][8]=ll[i+1]
              print "QN value not a float: %s" % typeDict[currentType][8] 
          elif ll[i] == "QE" :
            try: 
              typeDict[currentType][9]=float(ll[i+1])
            except:
              typeDict[currentType][9]=ll[i+1]
              print "QE value not a float: %s" % typeDict[currentType][9] 
          elif ll[i] == "QS" :
            try: 
              typeDict[currentType][10]=float(ll[i+1])
            except:
              typeDict[currentType][10]=ll[i+1]
              print "QS value not a float: %s" % typeDict[currentType][10]
          elif ll[i] == "QW" :
            try: 
              typeDict[currentType][11]=float(ll[i+1])
            except:
              typeDict[currentType][11]=ll[i+1]
              print "QW value not a float: %s" % typeDict[currentType][11] 
          elif ll[i] == "n" or ll[i] == "number":
            cells[-1].number=int(ll[i+1])
          elif ll[i] == "l" or ll[i] == "length": # length in "microns"
            cells[-1].length=int(float(ll[i+1])/pixelSize+0.49999)
            if includeWall:
              cells[-1].length -= 1
          elif ll[i] == "lC" or ll[i] == "lCortex": # length in "microns"
            cells[-1].lC=int(float(ll[i+1])/pixelSize+0.49999)
          elif ll[i] == "lT" or ll[i] == "lThread": # length in "microns"
            cells[-1].lT=int(float(ll[i+1])/pixelSize+0.49999)
          elif ll[i] == "nVl" or ll[i] == "nVy": 
            cells[-1].nVacY=int(ll[i+1])
          elif ll[i] == "nVw" or ll[i] == "nVx": 
            cells[-1].nVacX=int(ll[i+1])
          elif ll[i] == "c":
            try: 
              cells[-1].initConc=float(ll[i+1])
            except:
              print "initConc not a float: %s" % ll[i+1]
              if not concRefType:  
                cells[-1].initConc=(ll[i+1])
              else:
                print "aborting"
                return
          elif ll[i] == "o" or ll[i] == "offset" and iCell == 1: # offset only for the first cell type!
            cells[-1].offset=float(ll[i+1])
        for cc in range(iCell):    
          if cells[cc].offset  :
            if cc > 0: 
              print "Error that should not occur: offset for cell other than frist one. Offset: " + str(cells[cc].offset)
            #if cells[cc].offset > 1:
              #print "offset: " + str(cells[cc].offset)
            cells[cc].offset = int(cells[cc].offset * cells[cc].length + 0.4999)
            #if cells[cc].offset > 1:
              #print "offset adj: " + str(cells[cc].offset)
          if cells[cc].nVacX > 0:
            cells[cc].lVacX = int(((newXPixels-1) - 2*cells[cc].lC - (cells[cc].nVacX - 1)*cells[cc].lT)/cells[cc].nVacX)
            if cells[cc].lVacX * cells[cc].nVacX + 2*cells[cc].lC + (cells[cc].nVacX -1)*cells[cc].lT != (newXPixels-1):
              print "No symmetric cells possible with this resolution (X). Aborting" 
              return
            for p in range(cells[cc].lC):
              cells[cc].xVacs.append(0)
            for nn in range(cells[cc].nVacX):
              for p in range(cells[cc].lVacX):
                cells[cc].xVacs.append(1)
              if nn - 1 < cells[cc].nVacX:
                for p in range(cells[cc].lT):
                  cells[cc].xVacs.append(0)
            for p in range(cells[cc].lC):
              cells[cc].xVacs.append(0)
            cells[cc].lVacY = int((cells[cc].length - 2*cells[cc].lC - (cells[cc].nVacY - 1)*cells[cc].lT)/cells[cc].nVacY)
            if cells[cc].lVacY * cells[cc].nVacY + 2*cells[cc].lC + (cells[cc].nVacY -1)*cells[cc].lT != cells[cc].length:
              print "No symmetric cells possible with this resolution (Y). Aborting" 
              return
            for p in range(cells[cc].lC):
              cells[cc].yVacs.append(0)
            for nn in range(cells[cc].nVacY):
              for p in range(cells[cc].lVacY):
                cells[cc].yVacs.append(1)
              if nn - 1 < cells[cc].nVacY:
                for p in range(cells[cc].lT):
                  cells[cc].yVacs.append(0)
            for p in range(cells[cc].lC):
              cells[cc].yVacs.append(0)
            fVac=float(cells[cc].nVacX * cells[cc].nVacY * cells[cc].lVacX * cells[cc].lVacY) / (cells[cc].length * (newXPixels-1))
            print "Vacuole fraction: " + str(fVac)
          else:
            cells[cc].xVacs = [0]* (newXPixels -1)
            cells[cc].yVacs = [0]* cells[cc].length
            print "Vacuole fraction: 0."

        for i in range(newXPixels-1):
          grid[xPixels-2-i][0] = 1
          iConc[xPixels-2-i][0] = wallInitConc
          iY = 1
          iYlast = 1
          for iC in range(iCell):
            if iC == 0 and cells[iC].offset:
              iY=0
              for le in range(cells[iC].offset, cells[iC].length+1): ## hier gaat het mis met complex leaf shape
                try:
                  if cells[iC].xVacs[i] * cells[iC].yVacs[(iY)%(cells[iC].length+1)]:
                    grid[xPixels-2-i][iY]= 0
                    iConc[xPixels-2-i][iY]= 0
                  else:
                    grid[xPixels-2-i][iY]=cells[iC].type
                    iConc[xPixels-2-i][iY]=cells[iC].initConc
                except:
                  print xPixels, i, yPixels, iY, iCell, iC
                iY += 1
                if iY >= yPixels:
                  break
              if iY >= yPixels:
                break
              try:
                grid[xPixels-2-i][iY]=1
                iConc[xPixels-2-i][iY]=wallInitConc
              except:
                print "last", xPixels, i, yPixels, iY, iCell, iC
              iY += 1
              iYlast = iY
              if iY >= yPixels:
                break
            for n in range(cells[iC].number):
              for le in range(cells[iC].length):
                try:
                  if cells[iC].xVacs[i] * cells[iC].yVacs[(iY-iYlast)%(cells[iC].length+1)]:
                    grid[xPixels-2-i][iY]= 0
                    iConc[xPixels-2-i][iY]= 0
                  else:
                    grid[xPixels-2-i][iY]=cells[iC].type
                    iConc[xPixels-2-i][iY]=cells[iC].initConc
                except:
                  print xPixels, i, yPixels, iY, iCell, iC
                iY += 1
                if iY >= yPixels:
                  break
              if iY >= yPixels:
                break
              try:
                grid[xPixels-2-i][iY]=1
                iConc[xPixels-2-i][iY]=wallInitConc
              except:
                print "last", xPixels, i, yPixels, iY, iCell, iC
              iY += 1
              iYlast = iY
              if iY >= yPixels:
                break

      else: 
        print "Bad cellFile: " + str(ll)  
        
    else:
      print "Dont understand line: " + str(ll)


 
  infile.close()
  grid.append([0]*yPixels)
  iConc.append([0.]*yPixels)
  #for i in range(1,len(grid)-1):
		#grid[i][-1]=1
		#iConc[i][-1]=wallInitConc
  typeList=typeDict.values()
  typeList.sort() # TODO: remove double entries
  print (typeList)

  if concRefType:
    for ii in [0, -1]:
      print ii
      startPoint = 0
      for i in range(len(iConc)):
        if grid[i][ii] == concRefType:
          iConc[i][ii] = 1.
          startPoint = i
      k = startPoint - 1
      while k > -1:
        idK = grid[k][ii]
        if idK != 0:
          if idK != concRefType:
            if idK == grid[k+1][ii]:
              iConc[k][ii] = iConc[k+1][ii]
            elif idK < firstCellID:
              idK2 = grid[k+1][ii]
              t = 0 
              while typeList[t][0] < idK2:
                t += 1
              if typeList[t][0] != idK2:
                print "All has failed"
              iConc[k][ii] = iConc[k+1][ii]*typeList[t][5]/typeList[t][1]
            else:
              t = 0 
              while typeList[t][0] < idK:
                t += 1
              if typeList[t][0] != idK:
                print "Alas, I cannot swim"
              iConc[k][ii] = iConc[k+1][ii]*typeList[t][1]/typeList[t][3]
        k -= 1  
      k = startPoint + 1
      while k < len(grid):
        idK = grid[k][ii]
        if idK != 0:
          if idK != concRefType:
            if idK == grid[k-1][ii]:
              iConc[k][ii] = iConc[k-1][ii]
            elif idK < firstCellID:
              idK2 = grid[k-1][ii]
              if idK2 > 0:
                t = len(typeList) -1
                while typeList[t][0] > idK2:
                  t -= 1
                if typeList[t][0] != idK2:
                  print "All has failed again"
                iConc[k][ii] = iConc[k-1][ii]*typeList[t][3]/typeList[t][1]
            else:
              t = len(typeList) -1
              while typeList[t][0] > idK:
                t -= 1
              if typeList[t][0] != idK:
                print "Alas, I cannot speak"
              iConc[k][ii] = iConc[k-1][ii]*typeList[t][1]/typeList[t][5]
        k += 1  

  if noSideWall:
    tempGrid=deepcopy(iConc)
    iConc=[deepcopy(tempGrid[0])]
    for ii in range(2,len(tempGrid)-2):
      iConc.append(deepcopy(tempGrid[ii]))
    iConc.append(deepcopy(tempGrid[-1]))
    tempGrid=deepcopy(grid)
    grid=[deepcopy(tempGrid[0])]
    for ii in range(2,len(tempGrid)-2):
      grid.append(deepcopy(tempGrid[ii]))
    grid.append(deepcopy(tempGrid[-1]))
    
  # grid: aanpassen: wand op hoekpunten -> 2, etc
  if removeFakeWalls:
    nY=[-1,0,1,0, -1, -1 , 1 , 1] # N, E, S, W
    nX=[0,1,0,-1, -1 , 1 , -1, 1]
    for i in range(0,len(grid)):
      for j in range(len(grid[0])):
        if grid[i][j] == 1:
          cellCount=0
          for n in range(8):
            try:
              if grid[max(i-nX[n],0)][max(j-nY[n],0)] >= firstCellID:
                cellCount += 1
            except:
              pass
          if cellCount == 0:
            grid[i][j] = 0
            iConc[i][j] = 0
  if adjustIntersections:
    nY=[-1,0,1,0] # N, E, S, W
    nX=[0,1,0,-1]
    for i in range(1,len(grid)-1):
      for j in range(len(grid[0])):
        if grid[i][j] == 1:
          buren=[0,0,0,0]
          for n in range(4):
           try:
            if n==1 or n==3 or (n==0 and j > 0) or (n==2 and j < len(grid[0])-1):
              if grid[i+nX[n]][j+nY[n]] == 0: #try mirror image
                if not (n==2 and j==0) or (n==0 and j==len(grid[0])-1):
                  if grid[i-nX[n]][j-nY[n]] < firstCellID and grid[i-nX[n]][j-nY[n]] > 0:
                    buren[n]=1
              elif grid[i+nX[n]][j+nY[n]] < firstCellID:
                buren[n]=1
            else:
              if grid[i-nX[n]][j-nY[n]] < firstCellID and grid[i-nX[n]][j-nY[n]] > 0:
                buren[n]=1
           except:
              print i, j, len(grid), len(grid[0])
          if sum(buren) == 4:
            grid[i][j] = 2
          elif sum(buren) == 3:
            if buren[0] == 0:
              grid[i][j] = 5
              print buren
            elif buren[1] == 0:
              grid[i][j] = 6
            elif buren[2] == 0:
              grid[i][j] = 3
            elif buren[3] == 0:
              grid[i][j] = 4
            else:
              print "Major error in adjusting intersections!"
          elif sum(buren) == 2:
            if buren[0] == 0 and buren [2] == 0: # NS
              try:
                #if typeList[grid[i][j-1]-firstCellID-1][10] > TOO_SMALL and typeList[grid[i][j+1]-firstCellID-1][8] > TOO_SMALL:
                if pdTransport(typeDict[grid[i][j-1]][10]) and pdTransport(typeDict[grid[i][j+1]][8]):
                  grid[i][j] = 7
              except:
                pass
            elif buren[1] == 0 and buren [3] == 0: #EW
              try:
                #if typeList[grid[i-1][j]-firstCellID-1][11] > TOO_SMALL and typeList[grid[i+1][j]-firstCellID-1][9] > TOO_SMALL:
                if pdTransport(typeDict[grid[i-1][j]][11]) and pdTransport(typeDict[grid[i+1][j]][9]):
                  grid[i][j] = 7
              except:
                pass

  ##write
  #size="_"+str(len(grid))+"x"+str(len(grid[0]))
  #conc=open(sys.argv[2]+size+".conc",'w')
  #id=open(sys.argv[2]+size+".id",'w')
  #for j in range(len(grid[0])):
    #for i in range(len(grid)):
      #id.write(str(grid[i][j])+'\t')
      #conc.write(str(iConc[i][j])+'\t')
    #id.write('\n')
    #conc.write('\n')
  #conc.close()
  #id.close()

  #write
  if noFlux:
    size="_"+str(len(grid))+"x"+str(len(grid[0])+2)
  else:
    size="_"+str(len(grid))+"x"+str(len(grid[0]))
  conc=open(sys.argv[2]+size+".conc",'w')
  id=open(sys.argv[2]+size+".id",'w')
  if noFlux:
    for i in range (len(grid)):
      id.write("0\t")
      conc.write("0.\t")
    id.write('\n')
    conc.write('\n')
  for j in range(len(grid[0])):
    for i in range(len(grid)):
      id.write(str(grid[i][j])+'\t')
      conc.write(str(iConc[i][j])+'\t')
    id.write('\n')
    conc.write('\n')
  if noFlux:
    for i in range (len(grid)):
      id.write("0\t")
      conc.write("0.\t")
    id.write('\n')
    conc.write('\n')
  conc.close()
  id.close()
  p_str = float2string(pixelSize)
  w_str = float2string(wallPixelSize)
  pars=open(sys.argv[2]+".pars",'w')
  pars.write("outputDir\t"+os.getcwd()+"/"+sys.argv[2]+"_ADI_p"+p_str+"-w"+w_str+"\n")
  pars.write("initConcFileName\t"+sys.argv[2]+size+".conc\n")
  #pars.write("idFileName\t"+sys.argv[2]+size+".id\n")
  pars.write("typeFileName\t"+sys.argv[2]+size+".id\ninputType\ttype\n")
  pars.write("pointLength\t"+str(pixelSize)+"\n")
  pars.write("wallThickness\t"+str(wallPixelSize)+"\n")
  pars.write("xSize\t%d\n"%len(grid))
  if noFlux: 
    pars.write("ySize\t%d\n"%(2+len(grid[0])))
  else:
    pars.write("ySize\t%d\n"%len(grid[0]))
  pars.write("timeStep\t%s\nstopTime\t%s\nmeasureTime\t%s\ndiffusionType\tADIpenta\nD\t%f\nDwall\t%f\ndecayRateWall\t0\n"%(timeStep,stopTime,measureTime,Dcyto,Dwall))
  #pars.write("nCells\t%d\n"%typeList[-1][0])
  pars.write("nCellTypes\t%d\n"%typeList[-1][0]) 
  nT = firstCellID
  for t in typeList:
  # ignore all but first occurence of type nT
    while nT < t[0]:
      pars.write("cell\t%d\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f\t%f\n"%(nT,1,2,3,4,5,6,7,8,9,10,11))
      nT += 1
    if t[0] == nT:
      #pars.write("cell\t%d\t%f\t%f\t%f\t%f\t%f\t%f\t%f\n"%(t[0],t[1],t[2],t[3],t[4],t[5],t[6],t[7]))
      pars.write("cell\t"+str(t[0])+"\t"+str(t[1])+"\t"+str(t[2])+"\t"+str(t[3])+"\t"+str(t[4])+"\t"+str(t[5])+"\t"+str(t[6])+"\t"+str(t[7])+"\t"+str(t[8])+"\t"+str(t[9])+"\t"+str(t[10])+"\t"+str(t[11])+"\n")
      nT += 1
  pars.close()

def pdTransport(x):
  try:
    # assume all numbers are converterd to numerical type
    if x > TOO_SMALL:
      return True
  except:
    # assume string; if non-empty it is a "keyword" implying transport.
    if len(x) > 0:
      return True
  return False

def float2string(x):
  y="%f"%x
  y2=y.split("0")
  for i in range(len(y2)):
    if not y2[-1]:
      y2 = y2[:-1]
  x=y2[0]
  for i in range(1,len(y2)):
    x=x+"0"+y2[i]
  return x  

if __name__ == '__main__':
  main()
