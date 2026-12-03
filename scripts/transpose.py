#!/usr/bin/python3

import sys

def main():
  # bluntly assume a nice rectangular matrix, space separated.
  infile = open(sys.argv[1], 'r')
  try:
    outfile = open(sys.argv[2], 'w')
  except:
    outfile = open("transpose_"+sys.argv[1], 'w')
  data = []
  for line in infile:
    if line[0] != '#':  # do not transpose comment lines
      data.append(line.split())
  infile.close()
  if sys.argv[1][-3:] == "id":
    correct(data)
  for i in range(len(data[0])):
    for j in range(len(data)):
      outfile.write(data[j][i] + '\t')
    outfile.write('\n')
  outfile.close()

def correct(dd):
  for i in range(len(dd)):
    for j in range(len(dd[0])):
      if dd[i][j] == "3":
        dd[i][j] = "6"
      elif dd[i][j] == "4":
        dd[i][j] = "5"
      elif dd[i][j] == "5":
        dd[i][j] = "4"
      elif dd[i][j] == "6":
        dd[i][j] = "3"

if __name__ == '__main__':
  main()
