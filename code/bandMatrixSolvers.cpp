#include "PDplant.h"

/***************** class TridiagonalEquation ******************/
TridiagonalEquation::TridiagonalEquation(int m, bool makeB = true, bool skip = false) : n(m) {
	int i;
	A = new double* [n];
	for(i=0; i<n ; i++){
		A[i] = new double[3];
	}
  if (makeB)
    b = new double [n]; 
  else
    b = NULL;
  if (skip)
    skipList = new int [n];
  else
    skipList = NULL;
}


TridiagonalEquation::~TridiagonalEquation(void){
	int i;
	for (i=0; i<n ; i++){
		delete [] A[i];
		A[i] = NULL;
	}
	delete [] A;
	A = NULL;
  if (b != NULL)
  	delete [] b;
	b = NULL;
  if (skipList != NULL)
  	delete [] skipList;
	skipList = NULL;
}


bool TridiagonalEquation::solve(void){
	// Solve: A*U = b; Return U in b
	int i;
	double x;
	for (i=1;i<n; i++){
		x = -A[i][0]/A[i-1][1];
		A[i][1] += x*A[i-1][2];
		A[i][0] = 0.;
		b[i] += b[i-1]*x;
	}
	for (i=n-2; i>=0; i--){ //? Faster by (i=n-1; i>0 ; i--;)?
		x = -A[i][2]/A[i+1][1];
		b[i] += x*b[i+1];
		b[i+1] /= A[i+1][1];
	}
	b[0] /= A[0][1];
	return true;
};

bool TridiagonalEquation::solve(double ** b, int id_xy, Direction dir, int skipB = 0){
	// Solve: A*U = b; Return U in b
	int i;
  double x;
  if (skipList) {
    for (i=1 + skipB; i<n - skipB; i++){
      if (! skipList[i] ) {
        if (abs(A[i-1-skipList[i-1]][1] > ZERO_CUTOFF)) {
          x = -A[i][0]/A[i-1-skipList[i-1]][1];
          A[i][1] += x*A[i-1-skipList[i-1]][2];
          A[i][0] = 0.;
          if (dir == dir_x){
            b[i][id_xy] += b[i-1-skipList[i-1]][id_xy]*x;
          }
          else {
            b[id_xy][i] += b[id_xy][i-1-skipList[i-1]]*x;
          }
        }
      }
    }
    for (i=n-2 - skipB; i>=0+skipB; i--){ //? Faster by (i=n-1; i>0 ; i--;)?
      if (! skipList[i] ) {
        if (abs(A[i+1+skipList[i+1]][1] > ZERO_CUTOFF)) {
          x = -A[i][2]/A[i+1+skipList[i+1]][1];
          if (dir == dir_x) {
            b[i][id_xy] += x*b[i+1+skipList[i+1]][id_xy];
            b[i+1+skipList[i+1]][id_xy] /= A[i+1+skipList[i+1]][1];
          }
          else{
            b[id_xy][i] += x*b[id_xy][i+1+skipList[i+1]];
            b[id_xy][i+1+skipList[i+1]] /= A[i+1+skipList[i+1]][1];
          }
        }
      }
      if (dir == dir_x) {
        b[0+skipB][id_xy] /= A[0+skipB][1];
      }
      else{
        b[id_xy][0+skipB] /= A[0+skipB][1];
      }
    }
  }
  else {
    for (i=1 + skipB; i<n - skipB; i++){
      x = -A[i][0]/A[i-1][1];
      A[i][1] += x*A[i-1][2];
      A[i][0] = 0.;
      if (dir == dir_x){
        b[i][id_xy] += b[i-1][id_xy]*x;
      }
      else {
        b[id_xy][i] += b[id_xy][i-1]*x;
      }
    }
    for (i=n-2 - skipB; i>=0+skipB; i--){ //? Faster by (i=n-1; i>0 ; i--;)?
      x = -A[i][2]/A[i+1][1];
      if (dir == dir_x) {
        b[i][id_xy] += x*b[i+1][id_xy];
        b[i+1][id_xy] /= A[i+1][1];
      }
      else{
        b[id_xy][i] += x*b[id_xy][i+1];
        b[id_xy][i+1] /= A[i+1][1];
      }
    }
    if (dir == dir_x) {
      b[0+skipB][id_xy] /= A[0+skipB][1];
    }
    else{
      b[id_xy][0+skipB] /= A[0+skipB][1];
    }
  }
  return true;
};

bool TridiagonalEquation::solveUpdateConc(double ** b, int id_xy, Direction dir, int ** id, Parameters & p, int skipB = 0){
	// Solve: A*U = b; Return U in b
	int i;
  double x;
  if (skipList) {
    for (i=1 + skipB; i<n - skipB; i++){
      if (! skipList[i] ) {
        if (abs(A[i-1-skipList[i-1]][1] > ZERO_CUTOFF)) {
          x = -A[i][0]/A[i-1-skipList[i-1]][1];
          A[i][1] += x*A[i-1-skipList[i-1]][2];
          A[i][0] = 0.;
          if (dir == dir_x){
            b[i][id_xy] += b[i-1-skipList[i-1]][id_xy]*x;
          }
          else {
            b[id_xy][i] += b[id_xy][i-1-skipList[i-1]]*x;
          }
        }
      }
    }
    for (i=n-2 - skipB; i>=0+skipB; i--){ //? Faster by (i=n-1; i>0 ; i--;)?
      if (! skipList[i] ) {
        if (abs(A[i+1+skipList[i+1]][1] > ZERO_CUTOFF)) {
          x = -A[i][2]/A[i+1+skipList[i+1]][1];
          if (dir == dir_x) {
            b[i][id_xy] += x*b[i+1+skipList[i+1]][id_xy];
            b[i+1+skipList[i+1]][id_xy] /= A[i+1+skipList[i+1]][1];
            p.cellPars[id[i+1+skipList[i+1]][id_xy]].conc += b[i+1+skipList[i+1]][id_xy];
          }
          else{
            b[id_xy][i] += x*b[id_xy][i+1+skipList[i+1]];
            b[id_xy][i+1+skipList[i+1]] /= A[i+1+skipList[i+1]][1];
            p.cellPars[id[id_xy][i+1+skipList[i+1]]].conc += b[id_xy][i+1+skipList[i+1]];
          }
        }
      }
      if (dir == dir_x) {
        b[0+skipB][id_xy] /= A[0+skipB][1];
        p.cellPars[id[0+skipB][id_xy]].conc += b[0+skipB][id_xy];
      }
      else{
        b[id_xy][0+skipB] /= A[0+skipB][1];
        p.cellPars[id[id_xy][0+skipB]].conc += b[id_xy][0+skipB];
      }
    }
  }
  else {
    for (i=1 + skipB; i<n - skipB; i++){
      x = -A[i][0]/A[i-1][1];
      A[i][1] += x*A[i-1][2];
      A[i][0] = 0.;
      if (dir == dir_x){
        b[i][id_xy] += b[i-1][id_xy]*x;
      }
      else {
        b[id_xy][i] += b[id_xy][i-1]*x;
      }
    }
    for (i=n-2 - skipB; i>=0+skipB; i--){ //? Faster by (i=n-1; i>0 ; i--;)?
      x = -A[i][2]/A[i+1][1];
      if (dir == dir_x) {
        b[i][id_xy] += x*b[i+1][id_xy];
        b[i+1][id_xy] /= A[i+1][1];
        p.cellPars[id[i+1][id_xy]].conc += b[i+1][id_xy];
      }
      else{
        b[id_xy][i] += x*b[id_xy][i+1];
        b[id_xy][i+1] /= A[i+1][1];
        p.cellPars[id[id_xy][i+1]].conc += b[id_xy][i+1];
      }
    }
    if (dir == dir_x) {
      b[0+skipB][id_xy] /= A[0+skipB][1];
      p.cellPars[id[0+skipB][id_xy]].conc += b[0+skipB][id_xy];
    }
    else{
      b[id_xy][0+skipB] /= A[0+skipB][1];
      p.cellPars[id[id_xy][0+skipB]].conc += b[id_xy][0+skipB];
    }
  }
  return true;
};


/***************** class PentadiagonalEquation ******************/
PentadiagonalEquation::PentadiagonalEquation(int m, bool makeB = true) : n(m) {
	int i;
	A = new double* [n];
	for(i=0; i<n ; i++){
		A[i] = new double[5];
	}
  if (makeB)
    b = new double [n]; 
  else
    b = NULL;
}


PentadiagonalEquation::~PentadiagonalEquation(void){
	int i;
	for (i=0; i<n ; i++){
		delete [] A[i];
		A[i] = NULL;
	}
	delete [] A;
	A = NULL;
  if (b != NULL)
  	delete [] b;
	b = NULL;
}


bool PentadiagonalEquation::solve(void){
	// Solve: A*U = b; Return U in b
	int i;
	double x;
  for (i=0;i<n-1; i++){
    //if (abs(A[i+1][1]) > ZERO_CUTOFF) {
      x = -A[i+1][1]/A[i][2];
      A[i+1][2] += x*A[i][3];
      A[i+1][3] += x*A[i][4];
      A[i+1][1] = 0.;
      b[i+1] += b[i]*x;
    //}
    if (i < n-2){
      //if (abs(A[i+2][0]) > ZERO_CUTOFF) {
        x = -A[i+2][0]/A[i][2];
        A[i+2][1] += x*A[i][3];
        A[i+2][2] += x*A[i][4];
        A[i+2][0] = 0.;
        b[i+2] += b[i]*x;
      //}
    }
  }
  for (i=n; i>=1; i--){ //? Faster by (i=n-1; i>0 ; i--;)?
    //if (abs(A[i-1][3]) > ZERO_CUTOFF) { 
      x = -A[i-1][3]/A[i][2];
      A[i-1][3] = 0.;
      b[i-1] += x*b[i];
    //}
    if (i > 1){
      //if (abs(A[i-2][4]) > ZERO_CUTOFF) { 
        x = -A[i-2][4]/A[i][2];
        A[i-2][4] = 0.;
        b[i-2] += x*b[i];
      //}
    }
    b[i] /= A[i][2];
  }
  b[0] /= A[0][2];
  return true;
};

bool PentadiagonalEquation::solve(double ** b, int id_xy, Direction dir, int skipB = 0){
  // Solve: A*U = b; Return U in b
  // No skiplist!
  int i;
  double x;
  for (i=0 + skipB; i<n -1- skipB; i++){
    if (A[i][2] < ZERO_CUTOFF) {
      cerr << "Possible 0 division (step1): " << A[i][2] << " "  << i << " " << A[i+1][1] << " " << A[i+2][0] << "\n"; }
    if (A[i+1][1]){ 
      x = -A[i+1][1]/A[i][2];
      A[i+1][2] += x*A[i][3];
      A[i+1][3] += x*A[i][4];
      A[i+1][1] = 0.;
      if (dir == dir_x){
        b[i+1][id_xy] += b[i][id_xy]*x;
      }
      else {
        b[id_xy][i+1] += b[id_xy][i]*x;
      }
    }
    if (i < n-2 -skipB) {
      if (A[i+2][0]){ 
        x = -A[i+2][0]/A[i][2];
        A[i+2][1] += x*A[i][3];
        A[i+2][2] += x*A[i][4];
        A[i+2][0] = 0.;
        if (dir == dir_x){
          b[i+2][id_xy] += b[i][id_xy]*x;
        }
        else {
          b[id_xy][i+2] += b[id_xy][i]*x;
        }
      }
    }
  }
  for (i=n -1- skipB; i>=1+skipB; i--){ //? Faster by (i=n-1; i>0 ; i--;)?
    if (A[i][2] < ZERO_CUTOFF) {
      cerr << "Possible 0 division (step2): " << A[i][2] << " "  << i << " " << A[i-1][3] << " " << A[i-2][4] << "\n"; }
    if (A[i-1][3]) {
      x = -A[i-1][3]/A[i][2];
      A[i-1][3] = 0.;
      if (dir == dir_x) {
        b[i-1][id_xy] += x*b[i][id_xy];
      }
      else{
        b[id_xy][i-1] += x*b[id_xy][i];
      }
      }
    if (i > 1 +skipB) {
      if (A[i-2][4]){ 
        x = -A[i-2][4]/A[i][2];
        A[i-2][4] = 0.;
        if (dir == dir_x) {
          b[i-2][id_xy] += x*b[i][id_xy];
        }
        else{
          b[id_xy][i-2] += x*b[id_xy][i];
        }
      }
    }
    if (dir == dir_x) {
      b[i][id_xy] /= A[i][2];
    }
    else{
      b[id_xy][i] /= A[i][2];
    }
  }
  if (dir == dir_x) {
    b[0+skipB][id_xy] /= A[0+skipB][2];
  //cerr << A[0+skipB][2] << " edge " << b[0+skipB][id_xy] << "\n" ; 
  }
  else{
    b[id_xy][0+skipB] /= A[0+skipB][2];
  //cerr << A[0+skipB][2] << " edge " << b[id_xy][0+skipB] << "\n" ; 
  }
  return true;
};

bool PentadiagonalEquation::solveUpdateConc(double ** b, int id_xy, Direction dir, int ** id, Parameters & p, int skipB = 0){
  // Solve: A*U = b; Return U in b
  // No skiplist!
  // assumes that p.cellPars[xxx].conc is set to 0. before solving the whole system (many rows) and divided by p.cellPars[xxx].nX*p.cellPars[xxx].nY the whole system is solved.
  int i;
  double x;
  for (i=0 + skipB; i<n -1- skipB; i++){
    if (A[i][2] < ZERO_CUTOFF) {
      cerr << "Possible 0 division (step1): " << A[i][2] << " "  << i << " " << A[i+1][1] << " " << A[i+2][0] << "\n"; }
    if (A[i+1][1]){ 
      x = -A[i+1][1]/A[i][2];
      A[i+1][2] += x*A[i][3];
      A[i+1][3] += x*A[i][4];
      A[i+1][1] = 0.;
      if (dir == dir_x){
        b[i+1][id_xy] += b[i][id_xy]*x;
      }
      else {
        b[id_xy][i+1] += b[id_xy][i]*x;
      }
    }
    if (i < n-2 -skipB) {
      if (A[i+2][0]){ 
        x = -A[i+2][0]/A[i][2];
        A[i+2][1] += x*A[i][3];
        A[i+2][2] += x*A[i][4];
        A[i+2][0] = 0.;
        if (dir == dir_x){
          b[i+2][id_xy] += b[i][id_xy]*x;
        }
        else {
          b[id_xy][i+2] += b[id_xy][i]*x;
        }
      }
    }
  }
  for (i=n -1- skipB; i>=1+skipB; i--){ //? Faster by (i=n-1; i>0 ; i--;)?
    if (A[i][2] < ZERO_CUTOFF) {
      cerr << "Possible 0 division (step2): " << A[i][2] << " "  << i << " " << A[i-1][3] << " " << A[i-2][4] << "\n"; }
    if (A[i-1][3]) {
      x = -A[i-1][3]/A[i][2];
      A[i-1][3] = 0.;
      if (dir == dir_x) {
        b[i-1][id_xy] += x*b[i][id_xy];
      }
      else{
        b[id_xy][i-1] += x*b[id_xy][i];
      }
      }
    if (i > 1 +skipB) {
      if (A[i-2][4]){ 
        x = -A[i-2][4]/A[i][2];
        A[i-2][4] = 0.;
        if (dir == dir_x) {
          b[i-2][id_xy] += x*b[i][id_xy];
        }
        else{
          b[id_xy][i-2] += x*b[id_xy][i];
        }
      }
    }
    if (dir == dir_x) {
      b[i][id_xy] /= A[i][2];
      p.cellPars[id[i][id_xy]].conc += b[i][id_xy];
    }
    else{
      b[id_xy][i] /= A[i][2];
      p.cellPars[id[id_xy][i]].conc += b[id_xy][i];
    }
  }
  if (dir == dir_x) {
    b[0+skipB][id_xy] /= A[0+skipB][2];
    p.cellPars[id[0+skipB][id_xy]].conc += b[0+skipB][id_xy];
  //cerr << A[0+skipB][2] << " edge " << b[0+skipB][id_xy] << "\n" ; 
  }
  else{
    b[id_xy][0+skipB] /= A[0+skipB][2];
    p.cellPars[id[id_xy][0+skipB]].conc += b[id_xy][0+skipB];
  //cerr << A[0+skipB][2] << " edge " << b[id_xy][0+skipB] << "\n" ; 
  }
  return true;
};
