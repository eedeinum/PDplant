#!/usr/bin/python3

import sys

def  main():
  infile=open(sys.argv[1], 'r')
  for line in infile:
    if line[0] == "#":
       try: 
         outfile.close()
       except:
         pass
       outfile = open(sys.argv[1][:-4]+"_t"+line.split()[2]+".dat", 'w')
    outfile.write(line)
  infile.close()
  outfile.close()


if __name__ == '__main__':
  main()
