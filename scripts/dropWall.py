#!/usr/bin/python3

# usage: infile1(conc) infile2(id) [outfile]
import sys

def main():
  concfile = open(sys.argv[1], 'r')
  idfile = open(sys.argv[2], 'r')
  try:
    outfile = open(sys.argv[3], 'w')
  except:
    if sys.argv[1][-3:] == "dat":
      outfile = open(sys.argv[1][:-4]+"_noWall.conc", 'w')
    else: 
      outfile = open(sys.argv[1][:-5]+"_noWall.conc", 'w')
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
  for i in range(len(conc)):
    data.append([])
    for j in range(len(conc[0])):
      if int(ids[i][j]) >= 10:
        data[-1].append(conc[i][j])
  for d in data:
    for dd in d:
      outfile.write(dd + '\t')
    outfile.write('\n')
  outfile.close()
if __name__ == '__main__':
  main()

