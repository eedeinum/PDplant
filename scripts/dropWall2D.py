#!/usr/bin/python3

# usage: infile1(conc) infile2(id) [outfile]
import sys

def main():
  concfile = open(sys.argv[1], 'r')
  idfile = open(sys.argv[2], 'r')
  keepZero=False
  k=0
  try:
    keepZero=bool(sys.argv[3])
    k=1
  except:
    pass
  try:
    outfile = open(sys.argv[3+k], 'w')
  except:
    #outfile = open(sys.argv[1][:-5]+"_noWall.conc", 'w')
    outfile = open(".".join(sys.argv[1].split(".")[:-1])+"_noWall.conc", 'w')
  conc = []
  for line in concfile:
    if line[0] != "#":
      conc.append(line.split())
  concfile.close()
  ids = []
  for line in idfile:
    if line[0] != "#":
      ids.append(line.split())
  idfile.close()
  data = []
  firstLine=0
  dataLenDecr=0 
  if ids[0][1] == "0" and not keepZero:
    dataLenDecr = 2
    firstLine=1
  for i in range(len(ids[0])- dataLenDecr):
    data.append(["x"])
  dataLenDecr //=2
  for i in range(len(conc)):
    for j in range(firstLine,len(conc[0])):
      #if int(ids[i][j]) >= 10:
      if keep(int(ids[i][j]),keepZero):
        data[j - dataLenDecr].append(conc[i][j])
  #for i in xrange(len(conc)):
    #data.append(line.split())
    #for j in xrange(len(conc[0])):
      #if int(ids[i][j]) >= 10:
        #data[-1].append(conc[i][j])
  dataLens=[]
  newData=[]
  for i in range(len(data)):
    #print len(data[i])
    if len(data[i]) > 10 :
      dataLens.append(len(data[i]))
      newData.append(data[i])
  data=newData
  dataLens.sort()
  if keepZero:
    medianLen=dataLens[len(dataLens)//2]
    minLen = medianLen
    for d in dataLens:
      if d > 0.9*minLen:
        minLen = d
        break
  print(dataLens)
  if keepZero:
    dataCols = []
    for i in range(len(data)):
      if len(data[i]) >= minLen:
        dataCols.append(i)
    for j in range(1,minLen-1):
        for i in dataCols:
        #for i in xrange(len(data)):
          outfile.write(data[i][j]+'\t')
        outfile.write('\n')
  else:
    for j in range(1,dataLens[0]):
        for i in range(len(data)):
          outfile.write(data[i][j]+'\t')
        outfile.write('\n')
  #for d in data:
    #for dd in d:
      #outfile.write(dd + '\t')
    #outfile.write('\n')
  outfile.close()

def keep(i,keepZero):
  if i >= 10:
    return True
  if keepZero and i == 0:
    return True
  return False
    
if __name__ == '__main__':
  main()

