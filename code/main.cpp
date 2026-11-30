#include "PDplant.h"

int main(int argc, char* argv[]){
  System  * s1;
  s1 = new System(argv[1]);
  s1->run();
  delete s1;
  return 0;
}
