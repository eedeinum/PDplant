#include "PDplant.h"

double sqr(double d) {return d*d;};

/************************* Class NeighPars *************************************/
/*
NeighPars::NeighPars(CellPars & p) : parent (p) {
}

NeighPars::~NeighPars(void) {
}
*/
/*
double NeighPars::operator[] (int id) {
  double x;
  try{
    return elements.at[id];
  }
  catch (out_of_range) {
    elements.insert({id,findDefault()}); // Think of how to implement!
    return elements.at[id];
  }
}
*/

/************************* Class Grid ******************************************/
Grid::Grid(int x, int y, bool owner = false, int ** id_ptr = NULL) : xSize(x), ySize(y), ownerOfID(owner) {
  int i;
  conc = new double * [xSize];
  for(i=0; i<xSize; i++)
    conc[i] = new double[ySize];
  if (ownerOfID){
    id = new int * [xSize];
    for (i=0; i<xSize ; i++){
      id[i] = new int[ySize];
    }
  }
  else if (id_ptr)
    id = id_ptr;
  else {
    cerr << "Creating crippled grid: not owner of IDs, nor pointer given!\n";
    exit (1883);
  }
}

Grid::~Grid(void){
  int i;
  for (i=0; i<xSize; i++){
    delete [] conc[i];
    if (ownerOfID)
      delete [] id[i];
  }
  delete [] conc;
  conc = NULL;
  if (ownerOfID) {
    delete [] id;
  }
  id = NULL;
}

bool Grid::decay(Parameters & p){
  int i, j;
  double wallRate; //, cellRate;
  //cellRate = p.decayRateCell * p.timeStep;
  wallRate = p.decayRateWall * p.timeStep;
  for (i=1; i < xSize-1; i++){// don't change boundaries!
    for (j=1; j < ySize-1 ; j++) {
      switch (id[i][j]){
        case 0: // "medium" / nothing
          break;
	case 1: // wall
	case 2:
	case 3:
	case 4:
	case 5:
	case 6:
	case 7:
	  conc[i][j] -= conc[i][j]*wallRate;
	  break;
	default: // cell
	  conc[i][j] -= conc[i][j]*p.decayRateCell[id[i][j]] * p.timeStep; 
  break;
      }
    }
  }
  return true;
}


bool Grid::produce(Parameters & p){
  int i, j; 
  for (i=1; i < xSize-1; i++){ // don't change boundaries!
    for (j=1; j < ySize-1 ; j++) {
      switch (id[i][j]){
        case 0: // "medium" / nothing
          break;
	case 1: // wall / nothing
	case 2:
	case 3:
	case 4:
	case 5:
	case 6:
	case 7:
	  break;
	default: // cell
	  conc[i][j] += (1.-0.5* p.decayRateCell[id[i][j]])*p.Production[id[i][j]] * p.timeStep; 
	  //conc[i][j] += (1.)*p.Production[id[i][j]] * p.timeStep; 
      break;
      }
    }
  }
  return true;
}

bool Grid::diffuse(Parameters & p, Grid & gridNew, PDEconstants & pde, TridiagonalEquation & triX, TridiagonalEquation & triY, PentadiagonalEquation & pentaX, PentadiagonalEquation & pentaY ){
	switch (p.diffusionType) {
    case d_ADIpenta:
      diffuseProduceDecayADIpenta(p, gridNew, pde, pentaX, pentaY);
      break;
		case d_ADI:
			diffuseProduceDecayADI(p,  gridNew, pde, triX, triY);
			break;
		case d_FTCS:
		default:
    			decay(p);
    			produce(p);
			diffuseFTCS(p, gridNew, pde);
			break;
	}
  return true;
}

bool Grid::diffuseProduceDecayADI(Parameters & p, Grid & gridNew, PDEconstants & pde,   TridiagonalEquation & triX,  TridiagonalEquation & triY){
	int i,j,k,ii, jj,kN;
	double dt = p.timeStep;
  double factor;
	vector<int> qWallFix;

	// x Implicit
  
#ifdef DBG_CHECK_ALL
double ** testgrid; 
testgrid= new double * [xSize];
for(i=0; i<xSize; i++)
  testgrid[i] = new double[ySize];
for(i=0; i<xSize; i++){
  for(j=0; j<ySize; j++)
    testgrid[i][j] = conc[i][j];
}
#endif

	for (j=0; j<ySize; j++){
		for (i=0; i<xSize; i++){
			//triX.A[i][1]= 1. + 2*s;
			triX.A[i][1]= 1.;
      if (p.useSkipList)
        triX.skipList[i] = 0;
      k = id[i][j];
      if (k == 0)
        gridNew.conc[i][j] = conc[i][j] ; // Production not in wall 
      else if ( i == 0 || j == 0 || i == xSize -1 || j == ySize -1 )
        gridNew.conc[i][j] = conc[i][j] ; // no decay / production in unchanging boundary.
      else if (k < FIRST_CELL_ID){
        gridNew.conc[i][j] = conc[i][j] * pde.decayWall ; // Production not in wall 
      }
      else {
        //gridNew.conc[i][j] = conc[i][j] * pde.decayCell(p.cellPars[k].decay) + p.cellPars[k].Production * pde.decayProduction(p.cellPars[k].decay); // Linear production with time step: on average half of the total production available for decay.// Flawed, production too low.
        gridNew.conc[i][j] = conc[i][j] * pde.decayCell(p.cellPars[k].decay) + p.cellPars[k].Production * pde.decayProduction; // Linear production with time step
      }
      if ( i > 0 && j > 0 && i < xSize -1 && j < ySize - 1) {
				switch (id[i][j]) {
					case 0: // reflecting boundary
						triX.A[i][0] = 0.;
						triX.A[i][2] = 0.;
						break;
					case 2:// cross wall!
						for (int ss=0 ; ss < 3 ; ss+=2){
							k = id[i-1+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									triX.A[i][ss] = 0.;
									break;
								case 1:	// cross - wall
								case 7:	// cross - wall
									triX.A[i][ss] = -pde.sWall2Cross;
									triX.A[i][1] += pde.sWall2Cross;
									break;
								default:
									cerr << "Hel breekt los\n";
									break;
							}
						}
						break;
					case 1:	 // wall!
					case 7:	 // wall!
						//			if (i > 0){
						for (int ss=0 ; ss < 3 ; ss+=2){
							k = id[i-1+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									triX.A[i][ss] = 0.;
									break;
								case 1: // wall - wall
								case 7: // wall - wall
									triX.A[i][ss] = -pde.sWall;
									triX.A[i][1] += pde.sWall;
									break;
								case 2:	// cross - wall
									triX.A[i][ss] = -pde.sCross2Wall;
									triX.A[i][1] += pde.sCross2Wall;
									break;
								case 3:
								case 5:
									triX.A[i][ss] = -pde.sWedgeSide2Wall;
									triX.A[i][1] += pde.sWedgeSide2Wall;
									break;
								case 4:
								case 6:
									triX.A[i][ss] = -pde.sWedgeMid2Wall;
									triX.A[i][1] += pde.sWedgeMid2Wall;
									break;
								default: // transport!
                  if (ss) {
                    if (id[i][j] == 7) {
                      qWallFix.push_back(i);
                    }
                    //triX.A[i][2] = -pde.sTr2Wall * p.PoutWest[k];
                  }
                  triX.A[i][ss] = -pde.sTr2Wall * p.cellPars[k].Pout[ss+1]; // ss=2 (west=3) || ss==0 (east=1)
									//else
										//triX.A[i][0] = -pde.sTr2Wall * p.PoutEast[k];
									//triX.A[i][1] += pde.sTr2Wall * p.Pin[k]; 
									triX.A[i][1] += pde.sTr2Wall * p.cellPars[k].Pin; 
									break;
							}
						}
						break;
					case 3:
					case 5:
						for (int ss=0 ; ss < 3 ; ss+=2){
							k = id[i-1+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									triX.A[i][ss] = 0.;
									break;
								case 1: // wedge - wall
								case 7: // wedge - wall
									triX.A[i][ss] = -pde.sWall2WedgeSide;
									triX.A[i][1] += pde.sWall2WedgeSide;
									break;
								case 3:
								case 5:
									triX.A[i][ss] = -pde.sWedge2Wedge;
									triX.A[i][1] += pde.sWedge2Wedge;
									break;
								default:  // transport to cell (NB: no check for 2, 4, 6 errors)
									cerr << "De enge ziekte!\n";
									break;
							}
						}
						break;
					case 4:
					case 6:
						for (int ss=0 ; ss < 3 ; ss+=2){
							k = id[i-1+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									triX.A[i][ss] = 0.;
									break;
								case 1: // wedge - wall
								case 7: // wedge - wall
									triX.A[i][ss] = -pde.sWall2WedgeMid;
									triX.A[i][1] += pde.sWall2WedgeMid;
									break;
								case 4:
								case 6:
									triX.A[i][ss] = -pde.sWedge2Wedge;
									triX.A[i][1] += pde.sWedge2Wedge;
									break;
								default:  // transport to cell (NB: no check for 2, 3, 5 errors)
                  triX.A[i][ss] = -pde.sTr2Wedge * p.cellPars[k].Pout[ss+1]; // ss==0 (east=1) || ss==2 (west=3)
									/*if (ss)
										triX.A[i][2] = -pde.sTr2Wedge * p.PoutWest[k];
									else
										triX.A[i][0] = -pde.sTr2Wedge * p.PoutEast[k];*/
									//triX.A[i][1] += pde.sTr2Wedge * p.Pin[k]; 
									triX.A[i][1] += pde.sTr2Wedge * p.cellPars[k].Pin; 
									break;
							}
						}
						break;
					default: // cell!
						for (int ss=0 ; ss < 3 ; ss+=2){
							switch (id[i-1+ss][j]) {
								case 0: // reflecting boundary
									triX.A[i][ss] = 0.;
									break;
                case 7:
									k = id[i][j];
                  if ((ss && i+2 < p.xSize) || (!ss && i > 1)) {
                    triX.A[i][1] += pde.sTrCellCell * p.cellPars[k].q[id[i+2*(ss-1)][j]];  // ss==0 (i-2) || ss==2 (i+2)
                  }
									/*if (ss)
										triX.A[i][1] += pde.sTrCellCell * p.QEast[k];
									else
										triX.A[i][1] += pde.sTrCellCell * p.QWest[k];*/
                  // break missing on purpose
								case 1:	case 3: case 4: case 5: case 6: // transport!
									k = id[i][j];
                  triX.A[i][1] += pde.sTr2Cell * p.cellPars[k].Pout[3-ss]; // ss== 0 (west=3) || ss==2 (east=1)
									/*if (ss)
										triX.A[i][1] += pde.sTr2Cell * p.PoutEast[k];
									else
										triX.A[i][1] += pde.sTr2Cell * p.PoutWest[k]; */
									//triX.A[i][ss] = -pde.sTr2Cell * p.Pin[k]; 
									triX.A[i][ss] = -pde.sTr2Cell * p.cellPars[k].Pin; 
									break;
									// no check for case 2 == great misery!
								default:  // cell - cell
									triX.A[i][ss] = -pde.sCell;
									triX.A[i][1] += pde.sCell;
									break;
							}
						}
						break;
				}
				switch(id[i][j]) {
					case 0: // reflecting boundary
						break;
					case 1:	 // wall
					case 7:	 // wall
						//if (j > 0 ) {
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i][j+ss];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	 // wall - wall
								case 7:	 // wall - wall
									gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWall * pde.decayWall;
									break;
								case 2: // wall - cross
									gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sCross2Wall * pde.decayWall;
									break;
								case 3: case 5:  // wall - Mid
									gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWedgeMid2Wall * pde.decayWall;
									break;
								case 4: case 6:  // wall - Side
									gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWedgeSide2Wall * pde.decayWall;
									break;
								default: // transport!
                  gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wall *p.cellPars[k].Pout[1-ss] - conc[i][j] *pde.sTr2Wall * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); // ss==1 (north=0) || ss==-1 (south=2)
									/*if (ss > 0)
										gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wall *p.PoutNorth[k] - conc[i][j] *pde.sTr2Wall * p.Pin[k]) * pde.decayTransport[k];
									else
										gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wall *p.PoutSouth[k] - conc[i][j] *pde.sTr2Wall * p.Pin[k]) * pde.decayTransport[k];*/
									break;
							}
						}
						break;
					case 2:
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i][j+ss];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	case 7:	 // cross - wall
									gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWall2Cross * pde.decayWall;
									break;
							}
						}
						break;
					case 3: case 5:
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i][j+ss];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	case 7: // wedge - wall
									gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWall2WedgeMid * pde.decayWall;
									break;
								case 3: case 5:	 // wedge - wedge
									cerr << "Unspeakably awful adversy\n";
									gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWedge2Wedge * pde.decayWall;
									break;
								default: // transport!
                  gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.cellPars[k].Pout[1-ss] - conc[i][j] *pde.sTr2Wedge * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); //ss==-1(south=2) || ss==1 (north=0)
									/*if (ss > 0)
										gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.PoutNorth[k] - conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];
									else
										gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.PoutSouth[k] - conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k]; */
									break;
							}
						}
						break;
					case 4: case 6:
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i][j+ss];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	case 7: // wedge - wall
									gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWall2WedgeSide * pde.decayWall;
									break;
								case 4: case 6:	 // wedge - wedge
									gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWedge2Wedge * pde.decayWall;
									break;
								default: // transport!
									cerr << "The pain! The horror!\n";
									/*if (ss > 0) // West & East == wrong directions. This part should never be reached.
										gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.PoutWest[k] - conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];
									else
										gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.PoutEast[k] - conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k]; */
									break;
							}
						}
						break;
					default: // cell
						for (int ss=-1 ; ss < 2 ; ss+=2){
							switch (id[i][j+ss]) {
								case 0: // reflecting boundary
									break;
                case 7:
                  // assuming good grid: 7 only occurring between two cell pixels
                  k = id[i][j];
                  if ((ss > 0 && j+1 < ySize) || (ss < 0 && j > 1 )) {
                    kN=id[i][j+2*ss];  
                    if (kN >= FIRST_CELL_ID)
                      gridNew.conc[i][j] += p.cellPars[k].q[kN]*(((conc[i][j+2*ss] - conc[i][j]) * pde.sTrCellCell ) * pde.decayCell(0.5*(p.cellPars[k].decay + p.cellPars[kN].decay))); // ss==-1 (north) || ss==1 (south) (irrelevant)
                  }
                  /*if (ss > 0 && j+1 < ySize) {
                    if (kN >= FIRST_CELL_ID)
                      gridNew.conc[i][j] += p.QSouth[k]*(((conc[i][j+2*ss] - conc[i][j]) * pde.sTrCellCell ) * (pde.decayCell[k] + pde.decayCell[id[i][j+2*ss]])*0.5 );
                  }
                  else if (ss < 0 && j > 1 ) {
                    if (id[i][j+2*ss] >= FIRST_CELL_ID)
                      gridNew.conc[i][j] += p.QNorth[k]*(((conc[i][j+2*ss] - conc[i][j]) * pde.sTrCellCell ) * (pde.decayCell[k] + pde.decayCell[id[i][j+2*ss]])*0.5 );
                  } */
                  // break missing on purpose.
                case 1:	case 3: case 4: case 5: case 6:  // transport! // no check: 2 = disaster.
                  k = id[i][j];
                  gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Cell *p.cellPars[k].Pin - conc[i][j] *pde.sTr2Cell * p.cellPars[k].Pout[ss+1]) * pde.decayTransport(p.cellPars[k].decay); // ss=-1 (north=0) || ss==1 (south=2)
                  /*if (ss > 0)
										gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Cell *p.Pin[k] - conc[i][j] *pde.sTr2Cell * p.PoutSouth[k]) * pde.decayTransport[k];
									else
                    gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Cell *p.Pin[k] - conc[i][j] *pde.sTr2Cell * p.PoutNorth[k]) * pde.decayTransport[k]; */
									break;
								default: // cell - cell
									//gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sCell * pde.decayCell[k];
									gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sCell * pde.decayCell(p.cellPars[k].decay);
									break;
							}
						}
						break;
				}
			}
			else {
				triX.A[i][0] = 0.;
				triX.A[i][2] = 0.;
			}
		}
    while (qWallFix.size() > 0)  {
      
      ii = qWallFix.back();   
      qWallFix.pop_back();   
      if (p.useSkipList && abs(triX.A[ii][0] * triX.A[ii][2]) < ZERO_CUTOFF) {
        //if (p.useSkipList && abs(triX.A[ii][0]) < ZERO_CUTOFF && abs(triX.A[ii][2]) < ZERO_CUTOFF) {
        //if (p.QEast[id[ii-1][j]] * p.QWest[id[ii+1][j]] > ZERO_CUTOFF) {
        k=id[ii-1][j];
        kN=id[ii+1][j];
        if (p.cellPars[k].q[kN] * p.cellPars[kN].q[k] > ZERO_CUTOFF) {
          triX.skipList[ii] = 1;
          /*if (ii > 1) {
            triX.A[ii-1][2] = - pde.sTrCellCell * p.QEast[id[ii-1][j]];
            }
            if ( ii < xSize -2 ) {
            triX.A[ii+1][0] = - pde.sTrCellCell * p.QWest[id[ii+1][j]];
            }*/
          if (ii > 1) {
            triX.A[ii-1][2] = - pde.sTrCellCell * p.cellPars[k].q[kN];
          }
          if ( ii < xSize -2 ) {
            triX.A[ii+1][0] = - pde.sTrCellCell * p.cellPars[kN].q[k];
          }
        }
      }
      else {
        //if (p.QEast[id[ii-1][j]] * p.QWest[id[ii+1][j]] > ZERO_CUTOFF) {
          //if (ii > 1) {
            //factor = - pde.sTrCellCell * p.QEast[id[ii-1][j]]/triX.A[ii][0] ; 
            //gridNew.conc[ii-1][j] -= factor * gridNew.conc[ii][j];
            //triX.A[ii-1][1] -= factor * triX.A[ii][0];
            //triX.A[ii-1][2] -= factor * triX.A[ii][1];
          //}
          //if ( ii < xSize -2 ) {
            //factor = - pde.sTrCellCell * p.QWest[id[ii+1][j]]/triX.A[ii][2] ; 
            //gridNew.conc[ii+1][j] -= factor * gridNew.conc[ii][j];
            //triX.A[ii+1][1] -= factor * triX.A[ii][2];
            //triX.A[ii+1][0] -= factor * triX.A[ii][1];
          //}
        //}
        k=id[ii-1][j];
        kN=id[ii+1][j];
        if (p.cellPars[k].q[kN] * p.cellPars[kN].q[k] > ZERO_CUTOFF) {
          if (ii > 1) {
            factor = - pde.sTrCellCell * p.cellPars[k].q[kN]/triX.A[ii][0] ; 
            gridNew.conc[ii-1][j] -= factor * gridNew.conc[ii][j];
            triX.A[ii-1][1] -= factor * triX.A[ii][0];
            triX.A[ii-1][2] -= factor * triX.A[ii][1];
          }
          if ( ii < xSize -2 ) {
            factor = - pde.sTrCellCell * p.cellPars[kN].q[k]/triX.A[ii][2] ; 
            gridNew.conc[ii+1][j] -= factor * gridNew.conc[ii][j];
            triX.A[ii+1][1] -= factor * triX.A[ii][2];
            triX.A[ii+1][0] -= factor * triX.A[ii][1];
          }
        }
      }
    }

#ifdef DBG_SHOW_MATRIX
for (int ik=0 ; ik < xSize  ; ik++) {
 cerr << ik << " " << triX.A[ik][0] << " " << triX.A[ik][1] << " " << triX.A[ik][2] << " " << gridNew.conc[ik][j] << "\n";
}
if (j < 7) {
for (int ik=0 ; ik < xSize  ; ik++) {
  cerr << "xCheck1 " << i<< "," <<ik<< " " << " " << " " << gridNew.conc[ik][j] - conc[ik][j]  << "\n";
}
}
#endif

		triX.solve(gridNew.conc, j, dir_x, 0); 

#ifdef DBG_SHOW_MATRIX
if (j < 7) {
for (int ik=0 ; ik < xSize  ; ik++) {
  cerr << "xCheck2 " << i<< "," <<ik<< " " << " " << " " << gridNew.conc[ik][j] - conc[ik][j]  << " " << gridNew.conc[ik][j] <<  "\n";
}
}
#endif

	}

#ifdef DBG_CHECK_ALL
for(i=0; i<xSize; i++){
  for(j=0; j<ySize; j++)
//    cerr << "i,j,x: " << i << " " << j << " " << conc[i][j] << "\n" ; 
    if (abs(testgrid[i][j] - conc[i][j]) > ZERO_CUTOFF )
      cerr << "Illegal write to conc in function Grid::diffuseProduceDecayADI (x implicit). i = " << i << "; j = " << j << "\n";
}
#endif



	//for (i=0; i<xSize; i++) {  // don't change the boundary  -- fixed above!

	// y implicit

#ifdef DBG_CHECK_ALL
for(i=0; i<xSize; i++){
  for(j=0; j<ySize; j++)
    testgrid[i][j] = gridNew.conc[i][j];
}
#endif

#ifdef BOOKKEEPING_CONC
for (k=FIRST_CELL_ID ; k<=p.nCellIDs; k++ ) {
  p.cellPars[k].conc = 0.;
}
#endif

	for (i=0; i<xSize; i++){
		for (j=0; j<ySize; j++){
			triY.A[j][1]= 1.;
      if (p.useSkipList)
        triY.skipList[j] = 0;
      k = id[i][j];
      if (k == 0)
			  conc[i][j] = gridNew.conc[i][j] ; // Production not in wall 
      else if ( i == 0 || j == 0 || i == xSize -1 || j == ySize -1 )
        conc[i][j] = gridNew.conc[i][j] ; // no decay / production in unchanging boundary.
      else if (k < FIRST_CELL_ID)
  			conc[i][j] = gridNew.conc[i][j] * pde.decayWall ; // Production not in wall 
      else
        //conc[i][j] = gridNew.conc[i][j] * pde.decayCell[k] + p.Production[k] * pde.decayProduction[k]; // Linear production with time step: on average half of the total production available for decay.
        //conc[i][j] = gridNew.conc[i][j] * pde.decayCell(p.cellPars[k].decay) + p.cellPars[k].Production * pde.decayProduction(p.cellPars[k].decay); // Linear production with time step: on average half of the total production available for decay. // Flawed, production too low.
        conc[i][j] = gridNew.conc[i][j] * pde.decayCell(p.cellPars[k].decay) + p.cellPars[k].Production * pde.decayProduction; // Linear production with time step
			if ( i > 0 && j > 0 && i < xSize -1 && j < ySize - 1) {
				switch (id[i][j]) {
					case 0: // reflecting boundary
						triY.A[j][0] = 0.;
						triY.A[j][2] = 0.;
						break;
					case 2:// cross wall!
						for (int ss=0 ; ss < 3 ; ss+=2){
							k = id[i][j-1+ss];
							switch (k) {
								case 0: // reflecting boundary
									triY.A[j][ss] = 0.;
									break;
								case 1:	case 7:// cross - wall
									triY.A[j][ss] = -pde.sWall2Cross;
									triY.A[j][1] += pde.sWall2Cross;
									break;
								default:
									cerr << "Hel breekt los\n";
									break;
							}
						}
						break;
					case 1:	 // wall!
          case 7:
						//			if (i > 0){
						for (int ss=0 ; ss < 3 ; ss+=2){
							k = id[i][j-1+ss];
							switch (k) {
								case 0: // reflecting boundary
									triY.A[j][ss] = 0.;
									break;
								case 1: case 7: // wall - wall
									triY.A[j][ss] = -pde.sWall;
									triY.A[j][1] += pde.sWall;
									break;
								case 2:	// cross - wall
									triY.A[j][ss] = -pde.sCross2Wall;
									triY.A[j][1] += pde.sCross2Wall;
									break;
								case 3:
								case 5:
									triY.A[j][ss] = -pde.sWedgeMid2Wall;
									triY.A[j][1] += pde.sWedgeMid2Wall;
									break;
								case 4:
								case 6:
									triY.A[j][ss] = -pde.sWedgeSide2Wall;
									triY.A[j][1] += pde.sWedgeSide2Wall;
									break;
								default: // transport!
									if (ss) {
                    if ( id[i][j] == 7) {
                      qWallFix.push_back(j);
                    }
                    //triY.A[j][2] = -pde.sTr2Wall * p.PoutNorth[k];
                  }
                  triY.A[j][ss] = -pde.sTr2Wall * p.cellPars[k].Pout[2-ss]; //ss==2 (north=0) || ss==0 (south=2)
									//else
										//triY.A[j][0] = -pde.sTr2Wall * p.PoutSouth[k];
									//triY.A[j][1] += pde.sTr2Wall * p.Pin[k]; 
									triY.A[j][1] += pde.sTr2Wall * p.cellPars[k].Pin; 
									break;
							}
						}
						break;
					case 3:
					case 5:
						for (int ss=0 ; ss < 3 ; ss+=2){
							k = id[i][j-1+ss];
							switch (k) {
								case 0: // reflecting boundary
									triY.A[j][ss] = 0.;
									break;
								case 1: case 7:// wedge - wall
									triY.A[j][ss] = -pde.sWall2WedgeMid;
									triY.A[j][1] += pde.sWall2WedgeMid;
									break;
								case 3:
								case 5:
									triY.A[j][ss] = -pde.sWedge2Wedge;
									triY.A[j][1] += pde.sWedge2Wedge;
									break;
								default:  // transport to cell (NB: no check for 2, 4, 6 errors)
                  triY.A[j][ss] = -pde.sTr2Wedge * p.cellPars[k].Pout[2-ss]; // ss==0 (south=2) || ss==2 (north=0)
									/*if (ss)
										triY.A[j][2] = -pde.sTr2Wedge * p.PoutNorth[k];
									else
										triY.A[j][0] = -pde.sTr2Wedge * p.PoutSouth[k]; */
									//triY.A[j][1] += pde.sTr2Wedge * p.Pin[k]; 
									triY.A[j][1] += pde.sTr2Wedge * p.cellPars[k].Pin; 
									break;
							}
						}
						break;
					case 4:
					case 6:
						for (int ss=0 ; ss < 3 ; ss+=2){
							k = id[i][j-1+ss];
							switch (k) {
								case 0: // reflecting boundary
									triY.A[j][ss] = 0.;
									break;
								case 1: case 7:// wedge - wall
									triY.A[j][ss] = -pde.sWall2WedgeSide;
									triY.A[j][1] += pde.sWall2WedgeSide;
									break;
								case 4:
								case 6:
									triY.A[j][ss] = -pde.sWedge2Wedge;
									triY.A[j][1] += pde.sWedge2Wedge;
									break;
								default:  // transport to cell (NB: no check for 2, 3, 5 errors)
									cerr << "De enge Y-ziekte!\n";
									break;
							}
						}
						break;
					default: // cell!
						for (int ss=0 ; ss < 3 ; ss+=2){
							switch (id[i][j-1+ss]) {
								case 0: // reflecting boundary
									triY.A[j][ss] = 0.;
									break;
                case 7:
									k = id[i][j];
                  if ((ss && j+2 < p.ySize) || (!ss && j > 1)) { // ss==0 (j-2) || ss==2 (j+2)
                    kN=id[i][j+2*(ss-1)];
                    triY.A[j][1] += pde.sTrCellCell * p.cellPars[k].q[kN];
                  }
									/* if (ss)
                    triY.A[j][1] += pde.sTrCellCell * p.QSouth[k];
                  else
                    triY.A[j][1] += pde.sTrCellCell * p.QNorth[k]; */
                  // break missing on purpose
								case 1:	case 3: case 4: case 5: case 6: // transport!
									k = id[i][j];
                  triY.A[j][1] += pde.sTr2Cell * p.cellPars[k].Pout[ss]; // ss==0 (north=0) || ss==2 (south=2)
									/* if (ss)
										triY.A[j][1] += pde.sTr2Cell * p.PoutSouth[k];
									else
										triY.A[j][1] += pde.sTr2Cell * p.PoutNorth[k]; */
									//triY.A[j][ss] = -pde.sTr2Cell * p.Pin[k]; 
									triY.A[j][ss] = -pde.sTr2Cell * p.cellPars[k].Pin; 
									break;
								case 2:
									cerr << "Great misery!\n";
									break;
								default:  // cell - cell
									triY.A[j][ss] = -pde.sCell;
									triY.A[j][1] += pde.sCell;
									break;
							}
						}
						break;
				}
				//if (j > 0 && j < ySize - 1 ) { // don't change boundary
				switch(id[i][j]) {
					case 0: // reflecting boundary
						break;
					case 1:	case 7: // wall
						//if (j > 0 ) {
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	case 7: // wall - wall
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWall *pde.decayWall;
									break;
								case 2: // wall - cross
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sCross2Wall *pde.decayWall;
									break;
								case 3: case 5:  // wall - Side
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWedgeSide2Wall *pde.decayWall;
									break;
								case 4: case 6:  // wall - Mid
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWedgeMid2Wall *pde.decayWall;
									break;
								default: // transport!
                  conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wall *p.cellPars[k].Pout[2+ss] - gridNew.conc[i][j] *pde.sTr2Wall * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); // ss==-1 (east=1) || ss==1 (west=3)
									/* if (ss > 0)
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wall *p.PoutWest[k] - gridNew.conc[i][j] *pde.sTr2Wall * p.Pin[k]) * pde.decayTransport[k];
									else
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wall *p.PoutEast[k] - gridNew.conc[i][j] *pde.sTr2Wall * p.Pin[k]) * pde.decayTransport[k]; */
									break;
							}
						}
						break;
					case 2:
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	 case 7: // cross - wall
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWall2Cross *pde.decayWall;
									break;
							}
						}
						break;
					case 3: case 5:
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	case 7: // wedge - wall
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWall2WedgeSide * pde.decayWall;
									break;
								case 3: case 5:	 // wedge - wedge
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWedge2Wedge * pde.decayWall;
									break;
								default: // transport!
									cerr << "Unspeakably awful adversy in the other direction\n";
									/*if (ss > 0)
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.PoutNorth[k] - gridNew.conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];
									else
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.PoutSouth[k] - gridNew.conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k]; */
									break;
							}
						}
						break;
					case 4: case 6:
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	case 7: // wedge - wall
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWall2WedgeMid * pde.decayWall;
									break;
								case 4: case 6:	 // wedge - wedge
									cerr << "The pain! The horror! It strikes again!\n";
									//conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWedge2Wedge * pde.decayWall;
									break;
								default: // transport!
                  conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.cellPars[k].Pout[2+ss] - gridNew.conc[i][j] *pde.sTr2Wedge * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); //ss==1 (west=3) || ss==-1 (east=1)
									/*if (ss > 0)
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.PoutWest[k] - gridNew.conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];
									else
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.PoutEast[k] - gridNew.conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k]; */
									break;
							}
						}
						break;
					default: // cell
						for (int ss=-1 ; ss < 2 ; ss+=2){
							switch (id[i+ss][j]) {
								case 0: // reflecting boundary
									break;
                case 7:
                  // assuming good grid: 7 only occurring between two cell pixels
									k = id[i][j];
									if ((ss > 0 && i+1 < xSize) || (ss < 0 && i > 1 )) {
                    kN=id[i+2*ss][j];
                    if (kN >= FIRST_CELL_ID)
                      conc[i][j] += p.cellPars[k].q[kN]*(((gridNew.conc[i+2*ss][j] - gridNew.conc[i][j]) * pde.sTrCellCell ) * pde.decayCell(0.5*(p.cellPars[k].decay + p.cellPars[kN].decay) ));
                  }
									/* if (ss > 0 && i+1 < xSize) {
                    if (id[i+2*ss][j] >= FIRST_CELL_ID)
										conc[i][j] += p.QEast[k]*(((gridNew.conc[i+2*ss][j] - gridNew.conc[i][j]) * pde.sTrCellCell ) * (pde.decayCell[k] + pde.decayCell[id[i+2*ss][j]])*0.5 );
                  }
									else if (ss < 0 && i > 1 ) {
                    if (id[i+2*ss][j] >= FIRST_CELL_ID)
										conc[i][j] += p.QWest[k]*(((gridNew.conc[i+2*ss][j] - gridNew.conc[i][j]) * pde.sTrCellCell ) * (pde.decayCell[k] + pde.decayCell[id[i+2*ss][j]])*0.5 ) ;
} */
                  // break missing on purpose.
								case 1:	case 3: case 4: case 5: case 6: // transport! // no check: 2 = disaster.
									k = id[i][j];
                  conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Cell *p.cellPars[k].Pin - gridNew.conc[i][j] *pde.sTr2Cell * p.cellPars[k].Pout[2-ss]) * pde.decayTransport(p.cellPars[k].decay); // s== -1 (west=3) || ss==1 (east=1)
									/*if (ss > 0)
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Cell *p.Pin[k] - gridNew.conc[i][j] *pde.sTr2Cell * p.PoutEast[k]) * pde.decayTransport[k];
									else
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Cell *p.Pin[k] - gridNew.conc[i][j] *pde.sTr2Cell * p.PoutWest[k]) * pde.decayTransport[k]; */
									break;
								default: // cell - cell
									//conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sCell * pde.decayCell[k];
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sCell * pde.decayCell(p.cellPars[k].decay);
									break;
							}
						}
						break;
				}
			}
			else {
				triY.A[j][0] = 0.;
				triY.A[j][2] = 0.;
			}
		}

    //for (int xxj = 0 ; xxj < ySize ; xxj++){
      //if (abs(triY.A[xxj][0] +triY.A[xxj][1] +  triY.A[xxj][2] - 1 ) > ZERO_CUTOFF)
        //cerr << "triY error: i=" << i << "; j=" << xxj << "; id=" << id[i][xxj] <<   "; triY=" <<triY.A[xxj][0] +triY.A[xxj][1] +  triY.A[xxj][2] - 1 << " should be: " << pde.sTrCellCell * p.QSouth[11] << "\n";
    //}

    while (qWallFix.size() > 0)  {
      jj = qWallFix.back();
      qWallFix.pop_back();   
      if (p.useSkipList && abs(triY.A[jj][0] * triY.A[jj][2]) < ZERO_CUTOFF) {
        //if (p.useSkipList && abs(triY.A[jj][0]) < ZERO_CUTOFF && abs(triY.A[jj][2]) < ZERO_CUTOFF) {
        /*if (p.QSouth[id[i][jj-1]] * p.QNorth[id[i][jj+1]] > ZERO_CUTOFF) {
          triY.skipList[jj] = 1;
          if (jj > 1 ) {
            triY.A[jj-1][2] = - pde.sTrCellCell * p.QSouth[id[i][jj-1]];
          }
          if ( jj < ySize -2 ) {
            triY.A[jj+1][0] = - pde.sTrCellCell * p.QNorth[id[i][jj+1]];
          }
        } */
        k=id[i][jj-1];
        kN=id[i][jj+1];
        if (p.cellPars[k].q[kN] * p.cellPars[kN].q[k] > ZERO_CUTOFF) {
          triY.skipList[jj] = 1;
          if (jj > 1 ) {
            triY.A[jj-1][2] = - pde.sTrCellCell * p.cellPars[k].q[kN];
          }
          if ( jj < ySize -2 ) {
            triY.A[jj+1][0] = - pde.sTrCellCell * p.cellPars[kN].q[k];
          }
        }
      }
      else {
        /*if (p.QSouth[id[i][jj-1]] * p.QNorth[id[i][jj+1]] > ZERO_CUTOFF) {
          if (jj > 1 ) {
            factor = - pde.sTrCellCell * p.QSouth[id[i][jj-1]]/triY.A[jj][0] ; 
            //cerr << "factor: " << factor << "; triY: " << triY.A[jj][0] << " " << triY.A[jj][1] << " " << triY.A[jj][2] <<"\n";
            conc[i][jj-1] -= factor * conc[i][jj];
            triY.A[jj-1][1] -= factor * triY.A[jj][0];
            triY.A[jj-1][2] -= factor * triY.A[jj][1];
          }
          if ( jj < ySize -2 ) {
            factor = - pde.sTrCellCell * p.QNorth[id[i][jj+1]]/triY.A[jj][2] ; 
            conc[i][jj+1] -= factor * conc[i][jj];
            triY.A[jj+1][1] -= factor * triY.A[jj][2];
            triY.A[jj+1][0] -= factor * triY.A[jj][1];
          }
        } */
        k=id[i][jj-1];
        kN=id[i][jj+1];
        if (p.cellPars[k].q[kN] * p.cellPars[kN].q[k] > ZERO_CUTOFF) {
          if (jj > 1 ) {
            factor = - pde.sTrCellCell * p.cellPars[k].q[kN]/triY.A[jj][0] ; 
            //cerr << "factor: " << factor << "; triY: " << triY.A[jj][0] << " " << triY.A[jj][1] << " " << triY.A[jj][2] <<"\n";
            conc[i][jj-1] -= factor * conc[i][jj];
            triY.A[jj-1][1] -= factor * triY.A[jj][0];
            triY.A[jj-1][2] -= factor * triY.A[jj][1];
          }
          if ( jj < ySize -2 ) {
            factor = - pde.sTrCellCell * p.cellPars[kN].q[k]/triY.A[jj][2] ; 
            conc[i][jj+1] -= factor * conc[i][jj];
            triY.A[jj+1][1] -= factor * triY.A[jj][2];
            triY.A[jj+1][0] -= factor * triY.A[jj][1];
          }
        }
      }
    }

#ifdef DBG_SHOW_MATRIX
for (int ik=0 ; ik < ySize  ; ik++) {
 cerr << ik << " " << triY.A[ik][0] << " " << triY.A[ik][1] << " " << triY.A[ik][2] << " " << gridNew.conc[i][ik] << "\n";
}
if (i == 2) {
for (int ik=0 ; ik < ySize  ; ik++) {
  cerr << "yCheck1 " << ik<< " " << " " << " " << conc[i][ik] - gridNew.conc[i][ik]  << "\n";
}
}
#endif


#ifdef BOOKKEEPING_CONC
		triY.solveUpdateConc(conc, i, dir_y, id, p,0); 
#else
		triY.solve(conc, i, dir_y, 0); 
#endif

#ifdef DBG_SHOW_MATRIX
if (i == 2) {
for (int ik=0 ; ik < ySize  ; ik++) {
  cerr << "yCheck2 " << ik<< " " << " " << " " << conc[i][ik] - gridNew.conc[i][ik]  << " " << conc[i][ik] << "\n";
}
}
#endif

	}


#ifdef BOOKKEEPING_CONC
for (k=FIRST_CELL_ID ; k<=p.nCellIDs; k++ ) {
  p.cellPars[k].conc /= p.cellPars[k].nX*p.cellPars[k].nY;
}
#endif


#ifdef DBG_CHECK_ALL
for(i=0; i<xSize; i++){
  for(j=0; j<ySize; j++)
    cerr << "i,j,x: " << i << " " << j << " " << conc[i][j] << "\n" ; 
    if (abs(testgrid[i][j] - gridNew.conc[i][j]) > ZERO_CUTOFF )
      cerr << "Illegal write to gridNew.conc in function Grid::diffuseProduceDecayADI (y implicit). i = " << i << "; j = " << j << "\n";
}
for(i=0; i<xSize; i++)
  delete [] testgrid[i];
delete testgrid;  
#endif

	return true;
}

bool Grid::diffuseProduceDecayADIpenta(Parameters & p, Grid & gridNew, PDEconstants & pde,   PentadiagonalEquation & pentaX,  PentadiagonalEquation & pentaY){
  int i,j,k,ii, jj, kN;
  double dt = p.timeStep;
  double factor;
  // x Implicit

#ifdef DBG_CHECK_ALL
  double ** testgrid; 
  testgrid= new double * [xSize];
  for(i=0; i<xSize; i++)
    testgrid[i] = new double[ySize];
  for(i=0; i<xSize; i++){
    for(j=0; j<ySize; j++)
      testgrid[i][j] = conc[i][j];
  }
#endif

  for (j=0; j<ySize; j++){
    for (i=0; i<xSize; i++){
      pentaX.A[i][0]= 0.;
      pentaX.A[i][1]= 0.;
      pentaX.A[i][2]= 1.;
      pentaX.A[i][3]= 0.;
      pentaX.A[i][4]= 0.;
      k = id[i][j];
      if (k == 0)
        gridNew.conc[i][j] = conc[i][j] ; // Production not in wall 
      else if ( i == 0 || j == 0 || i == xSize -1 || j == ySize -1 )
        gridNew.conc[i][j] = conc[i][j] ; // no decay / production in unchanging boundary.
      else if (k < FIRST_CELL_ID){
        gridNew.conc[i][j] = conc[i][j] * pde.decayWall ; // Production not in wall 
      }
      else {
        //gridNew.conc[i][j] = conc[i][j] * pde.decayCell(p.cellPars[k].decay) + p.cellPars[k].Production * pde.decayProduction(p.cellPars[k].decay); // Linear production with time step: on average half of the total production available for decay. // Flawed, production too low.
        gridNew.conc[i][j] = conc[i][j] * pde.decayCell(p.cellPars[k].decay) + p.cellPars[k].Production * pde.decayProduction; // Linear production with time step.
      }
      if ( i > 0 && j > 0 && i < xSize -1 && j < ySize - 1) {
        switch (id[i][j]) {
          case 0: // reflecting boundary
            break;
          case 2:// cross wall!
            for (int ss=1 ; ss < 4 ; ss+=2){
              k = id[i-2+ss][j];
              switch (k) {
                case 0: // reflecting boundary
                  pentaX.A[i][ss] = 0.;
                  break;
                case 1:	// cross - wall
                case 7:	// cross - wall
                  pentaX.A[i][ss] = -pde.sWall2Cross;
                  pentaX.A[i][2] += pde.sWall2Cross;
                  break;
                default:
                  cerr << "Hel breekt los\n";
                  break;
              }
            }
            break;
          case 1:	 // wall!
          case 7:	 // wall!
            //			if (i > 0){
            for (int ss=1 ; ss < 4 ; ss+=2){
              k = id[i-2+ss][j];
              switch (k) {
                case 0: // reflecting boundary
                  pentaX.A[i][ss] = 0.;
                  break;
                case 1: // wall - wall
                case 7: // wall - wall
                  pentaX.A[i][ss] = -pde.sWall;
                  pentaX.A[i][2] += pde.sWall;
                  break;
                case 2:	// cross - wall
                  pentaX.A[i][ss] = -pde.sCross2Wall;
                  pentaX.A[i][2] += pde.sCross2Wall;
                  break;
                case 3:
                case 5:
                  pentaX.A[i][ss] = -pde.sWedgeSide2Wall;
                  pentaX.A[i][2] += pde.sWedgeSide2Wall;
                  break;
                case 4:
                case 6:
                  pentaX.A[i][ss] = -pde.sWedgeMid2Wall;
                  pentaX.A[i][2] += pde.sWedgeMid2Wall;
                  break;
                default: // transport!
                  pentaX.A[i][ss] = -pde.sTr2Wall * p.cellPars[k].Pout[ss]; // ss==3 (west=3) || ss==1 (east=1)
                  /*if (ss == 3) {
                    //pentaX.A[i][3] = -pde.sTr2Wall * p.PoutWest[k];
                    pentaX.A[i][3] = -pde.sTr2Wall * p.cellPars[k].Pout[3];
                  }
                  else
                    //pentaX.A[i][1] = -pde.sTr2Wall * p.PoutEast[k];
                    pentaX.A[i][1] = -pde.sTr2Wall * p.cellPars[k].Pout[1];*/
                  //pentaX.A[i][2] += pde.sTr2Wall * p.Pin[k]; 
                  pentaX.A[i][2] += pde.sTr2Wall * p.cellPars[k].Pin; 
                  break;
              }
            }
            break;
          case 3:
          case 5:
            for (int ss=1 ; ss < 4 ; ss+=2){
              k = id[i-2+ss][j];
              switch (k) {
                case 0: // reflecting boundary
                  pentaX.A[i][ss] = 0.;
                  break;
                case 1: // wedge - wall
                case 7: // wedge - wall
                  pentaX.A[i][ss] = -pde.sWall2WedgeSide;
                  pentaX.A[i][2] += pde.sWall2WedgeSide;
                  break;
                case 3:
                case 5:
                  pentaX.A[i][ss] = -pde.sWedge2Wedge;
                  pentaX.A[i][2] += pde.sWedge2Wedge;
                  break;
                default:  // transport to cell (NB: no check for 2, 4, 6 errors)
                  cerr << "De enge ziekte!\n";
                  break;
              }
            }
            break;
          case 4:
          case 6:
            for (int ss=1 ; ss < 4 ; ss+=2){
              k = id[i-2+ss][j];
              switch (k) {
                case 0: // reflecting boundary
                  pentaX.A[i][ss] = 0.;
                  break;
                case 1: // wedge - wall
                case 7: // wedge - wall
                  pentaX.A[i][ss] = -pde.sWall2WedgeMid;
                  pentaX.A[i][2] += pde.sWall2WedgeMid;
                  break;
                case 4:
                case 6:
                  pentaX.A[i][ss] = -pde.sWedge2Wedge;
                  pentaX.A[i][2] += pde.sWedge2Wedge;
                  break;
                default:  // transport to cell (NB: no check for 2, 3, 5 errors)
                  pentaX.A[i][ss] = -pde.sTr2Wedge * p.cellPars[k].Pout[ss]; // ss== 3 (west=3) || ss == 1 (east=1)
                  /*if (ss == 3)
                    //pentaX.A[i][3] = -pde.sTr2Wedge * p.PoutWest[k];
                    pentaX.A[i][3] = -pde.sTr2Wedge * p.cellPars[k].Pout[3];
                  else
                    //pentaX.A[i][1] = -pde.sTr2Wedge * p.PoutEast[k];
                    pentaX.A[i][1] = -pde.sTr2Wedge * p.cellPars[k].Pout[1];*/
                  pentaX.A[i][2] += pde.sTr2Wedge * p.cellPars[k].Pin; 
                  break;
              }
            }
            break;
          default: // cell!
            for (int ss=1 ; ss < 4 ; ss+=2){
              switch (id[i-2+ss][j]) {
                case 0: // reflecting boundary
                  pentaX.A[i][ss] = 0.;
                  break;
                case 7:
                  k = id[i][j];
                  if (ss == 3) {
                    if ( i < xSize -2 && id[i+2][j] >= FIRST_CELL_ID ) {
                      //pentaX.A[i][2] += pde.sTrCellCell * p.QEast[k];
                      //pentaX.A[i][4] = -pde.sTrCellCell * p.QEast[k];  // Assuming proper parameters: respective p.QEast[k] == p.QWest[neigh]
                      pentaX.A[i][2] += pde.sTrCellCell * p.cellPars[k].q[id[i+2][j]];
                      pentaX.A[i][4] = -pde.sTrCellCell * p.cellPars[k].q[id[i+2][j]];  // Assuming proper parameters: respective p.cellPars[k].q[neigh] == p.cellPars[neigh].q[k]
                    }
                  }
                  else {
                    if ( i > 1 && id[i-2][j] >= FIRST_CELL_ID ) {
                      //pentaX.A[i][2] += pde.sTrCellCell * p.QWest[k];
                      //pentaX.A[i][0] = -pde.sTrCellCell * p.QWest[k];  // Assuming proper parameters: respective p.QEast[neigh] == p.QWest[k]
                      pentaX.A[i][2] += pde.sTrCellCell * p.cellPars[k].q[id[i-2][j]];
                      pentaX.A[i][0] = -pde.sTrCellCell * p.cellPars[k].q[id[i-2][j]];  // Assuming proper parameters: respective p.cellPars[k].q[neigh] == p.cellPars[neigh].q[k]
                    }
                  }
                  // break missing on purpose
                case 1:	case 3: case 4: case 5: case 6: // transport!
                  k = id[i][j];
                  pentaX.A[i][2] += pde.sTr2Cell * p.cellPars[k].Pout[4-ss];//ss==3 (east=1) || ss==1 (west=3)
                  /*if (ss == 3 )
                    //pentaX.A[i][2] += pde.sTr2Cell * p.PoutEast[k];
                    pentaX.A[i][2] += pde.sTr2Cell * p.cellPars[k].Pout[1];
                  else
                    //pentaX.A[i][2] += pde.sTr2Cell * p.PoutWest[k];
                    pentaX.A[i][2] += pde.sTr2Cell * p.cellPars[k].Pout[3];*/
                  //pentaX.A[i][ss] = -pde.sTr2Cell * p.Pin[k]; 
                  pentaX.A[i][ss] = -pde.sTr2Cell * p.cellPars[k].Pin; 
                  break;
                  // no check for case 2 == great misery!
                default:  // cell - cell
                  pentaX.A[i][ss] = -pde.sCell;
                  pentaX.A[i][2] += pde.sCell;
                  break;
              }
            }
            break;
        }
        switch(id[i][j]) {
          case 0: // reflecting boundary
            break;
          case 1:	 // wall
          case 7:	 // wall
            //if (j > 0 ) {
            for (int ss=-1 ; ss < 2 ; ss+=2){
              k = id[i][j+ss];
              switch (k) {
                case 0: // reflecting boundary
                  break;
                case 1:	 // wall - wall
                case 7:	 // wall - wall
                  gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWall * pde.decayWall;
                  break;
                case 2: // wall - cross
                  gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sCross2Wall * pde.decayWall;
                  break;
                case 3: case 5:  // wall - Mid
                  gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWedgeMid2Wall * pde.decayWall;
                  break;
                case 4: case 6:  // wall - Side
                  gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWedgeSide2Wall * pde.decayWall;
                  break;
                default: // transport!
                  gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wall *p.cellPars[k].Pout[1-ss] - conc[i][j] *pde.sTr2Wall * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); // ss=1 (north=0) || ss=-1 (south=2)
                  /*
                  if (ss > 0)
                    //gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wall *p.PoutNorth[k] - conc[i][j] *pde.sTr2Wall * p.Pin[k]) * pde.decayTransport[k];
                    gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wall *p.cellPars[k].Pout[0] - conc[i][j] *pde.sTr2Wall * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay);
                  else
                    //gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wall *p.PoutSouth[k] - conc[i][j] *pde.sTr2Wall * p.Pin[k]) * pde.decayTransport[k];
                    gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wall *p.cellPars[k].Pout[2] - conc[i][j] *pde.sTr2Wall * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); */
                  break;
              }
            }
            break;
          case 2:
            for (int ss=-1 ; ss < 2 ; ss+=2){
              k = id[i][j+ss];
              switch (k) {
                case 0: // reflecting boundary
                  break;
                case 1:	case 7:	 // cross - wall
                  gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWall2Cross * pde.decayWall;
                  break;
              }
            }
            break;
          case 3: case 5:
            for (int ss=-1 ; ss < 2 ; ss+=2){
              k = id[i][j+ss];
              switch (k) {
                case 0: // reflecting boundary
                  break;
                case 1:	case 7: // wedge - wall
                  gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWall2WedgeMid * pde.decayWall;
                  break;
                case 3: case 5:	 // wedge - wedge
                  cerr << "Unspeakably awful adversy\n";
                  gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWedge2Wedge * pde.decayWall;
                  break;
                default: // transport!
                  gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.cellPars[k].Pout[1-ss] - conc[i][j] *pde.sTr2Wedge * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); // ss=1 (north=0) || ss=-1 (south=2)
                  /*if (ss > 0)
                    //gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.PoutNorth[k] - conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];
                    gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.cellPars[k].Pout[0] - conc[i][j] *pde.sTr2Wedge * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay);
                  else
                    //gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.PoutSouth[k] - conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];
                    gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.cellPars[k].Pout[2] - conc[i][j] *pde.sTr2Wedge * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); */
                  break;
              }
            }
            break;
          case 4: case 6:
            for (int ss=-1 ; ss < 2 ; ss+=2){
              k = id[i][j+ss];
              switch (k) {
                case 0: // reflecting boundary
                  break;
                case 1:	case 7: // wedge - wall
                  gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWall2WedgeSide * pde.decayWall;
                  break;
                case 4: case 6:	 // wedge - wedge
                  gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sWedge2Wedge * pde.decayWall;
                  break;
                default: // transport!
                  cerr << "The pain! The horror!\n";
  /*
                  if (ss > 0) // West & East == wrong directions. This part should never be reached.
                    //gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.PoutWest[k] - conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];
                    gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.cellPars.Pout[3] - conc[i][j] *pde.sTr2Wedge * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay);
                  else
                    //gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.PoutEast[k] - conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];
                    gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Wedge *p.cellPars[k].Pout[1] - conc[i][j] *pde.sTr2Wedge * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); */
                  break;
              }
            }
            break;
          default: // cell
            for (int ss=-1 ; ss < 2 ; ss+=2){
              switch (id[i][j+ss]) {
                case 0: // reflecting boundary
                  break;
                case 7:
                  // assuming good grid: 7 only occurring between two cell pixels
                  k = id[i][j];
                  // Merged 2 cases.
                  if ((ss > 0 && j+2 < ySize)||(ss < 0 && j > 1 )) {
                    kN = id[i][j+2*ss];
                    if (kN >= FIRST_CELL_ID)
                      //gridNew.conc[i][j] += p.QSouth[k]*(((conc[i][j+2*ss] - conc[i][j]) * pde.sTrCellCell ) * (pde.decayCell[k] + pde.decayCell[id[i][j+2*ss]])*0.5 );
                      gridNew.conc[i][j] += p.cellPars[k].q[kN]*(((conc[i][j+2*ss] - conc[i][j]) * pde.sTrCellCell ) * pde.decayCell(0.5*(p.cellPars[k].decay + p.cellPars[kN].decay)));
                  }
                  //else if (ss < 0 && j > 1 ) {
                    //if (id[i][j+2*ss] >= FIRST_CELL_ID)
                      ////gridNew.conc[i][j] += p.QNorth[k]*(((conc[i][j+2*ss] - conc[i][j]) * pde.sTrCellCell ) * (pde.decayCell[k] + pde.decayCell[id[i][j+2*ss]])*0.5 );
                      //gridNew.conc[i][j] += p.cellPars[k].q[id[i][j+2*ss]]*(((conc[i][j+2*ss] - conc[i][j]) * pde.sTrCellCell ) * (pde.decayCell[k] + pde.decayCell[id[i][j+2*ss]])*0.5 );
                 // }
                  // break missing on purpose.
                case 1:	case 3: case 4: case 5: case 6:  // transport! // no check: 2 = disaster.
                  k = id[i][j];
                  gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Cell *p.cellPars[k].Pin - conc[i][j] *pde.sTr2Cell * p.cellPars[k].Pout[1+ss]) * pde.decayTransport(p.cellPars[k].decay); // ss==1 (south=2) || ss==-1 (north=0)
                  /*
                  if (ss > 0)
                    //gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Cell *p.Pin[k] - conc[i][j] *pde.sTr2Cell * p.PoutSouth[k]) * pde.decayTransport[k];
                    gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Cell *p.cellPars[k].Pin - conc[i][j] *pde.sTr2Cell * p.cellPars[k].Pout[2]) * pde.decayTransport(p.cellPars[k].decay);
                  else
                      //gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Cell *p.Pin[k] - conc[i][j] *pde.sTr2Cell * p.PoutNorth[k]) * pde.decayTransport[k];
                      gridNew.conc[i][j] += (conc[i][j+ss] *pde.sTr2Cell *p.cellPars[k].Pin - conc[i][j] *pde.sTr2Cell * p.cellPars[k].Pout[0]) * pde.decayTransport(p.cellPars[k].decay); */
                    break;
                  default: // cell - cell
                    //gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sCell * pde.decayCell[k];
                    gridNew.conc[i][j] += (conc[i][j+ss] - conc[i][j]) *pde.sCell * pde.decayCell(p.cellPars[k].decay);
									break;
							}
						}
						break;
				}
			}
			//else {
				//pentaX.A[i][1] = 0.;
				//pentaX.A[i][3] = 0.;
			//}
		} 

#ifdef DBG_SHOW_MATRIX
for (int ik=0 ; ik < xSize  ; ik++) {
 cerr << ik << " " << pentaX.A[ik][0] << " " << pentaX.A[ik][1] << " " << pentaX.A[ik][2] << " " << pentaX.A[ik][3] << " " << pentaX.A[ik][4]  << " " << gridNew.conc[ik][j] << "\n";
}
if (j < 7) {
for (int ik=0 ; ik < xSize  ; ik++) {
  cerr << "xCheck1 " << i<< "," <<ik<< " " << " " << " " << gridNew.conc[ik][j] - conc[ik][j]  << "\n";
}
}
#endif

        //if (p.diffusionType == d_ADIpenta) {
          pentaX.solve(gridNew.conc, j, dir_x, 0); 
        //}
        //else {
          //pentaX.solve2(gridNew.conc, j, dir_x, 0); 
        //}

#ifdef DBG_SHOW_MATRIX
if (j < 7) {
for (int ik=0 ; ik < xSize  ; ik++) {
  cerr << "xCheck2 " << i<< "," <<ik<< " " << " " << " " << gridNew.conc[ik][j] - conc[ik][j]  << " " << gridNew.conc[ik][j] <<  "\n";
}
}
#endif

	}

#ifdef DBG_CHECK_ALL
for(i=0; i<xSize; i++){
  for(j=0; j<ySize; j++)
    cerr << "i,j,x (x): " << i << " " << j << " " << gridNew.conc[i][j] << "\n" ; 
    if (abs(testgrid[i][j] - conc[i][j]) > ZERO_CUTOFF )
      cerr << "Illegal write to conc in function Grid::diffuseProduceDecayADI (x implicit). i = " << i << "; j = " << j << "\n";
}
#endif



	//for (i=0; i<xSize; i++) {  // don't change the boundary  -- fixed above!

	// y implicit

#ifdef DBG_CHECK_ALL
for(i=0; i<xSize; i++){
  for(j=0; j<ySize; j++)
    testgrid[i][j] = gridNew.conc[i][j];
}
#endif

#ifdef BOOKKEEPING_CONC
for (k=FIRST_CELL_ID ; k<=p.nCellIDs; k++ ) {
  p.cellPars[k].conc = 0.;
}
#endif


	for (i=0; i<xSize; i++){
		for (j=0; j<ySize; j++){
			pentaY.A[j][0]= 0.;
			pentaY.A[j][1]= 0.;
			pentaY.A[j][2]= 1.;
			pentaY.A[j][3]= 0.;
			pentaY.A[j][4]= 0.;
      k = id[i][j];
      if (k == 0)
			  conc[i][j] = gridNew.conc[i][j] ; // Production not in wall 
      else if ( i == 0 || j == 0 || i == xSize -1 || j == ySize -1 )
        conc[i][j] = gridNew.conc[i][j] ; // no decay / production in unchanging boundary.
      else if (k < FIRST_CELL_ID)
  			conc[i][j] = gridNew.conc[i][j] * pde.decayWall ; // Production not in wall 
      else
        //conc[i][j] = gridNew.conc[i][j] * pde.decayCell(p.cellPars[k].decay) + p.cellPars[k].Production * pde.decayProduction(p.cellPars[k].decay); // Linear production with time step: on average half of the total production available for decay. // Flawed, production too low.
        conc[i][j] = gridNew.conc[i][j] * pde.decayCell(p.cellPars[k].decay) + p.cellPars[k].Production * pde.decayProduction; // Linear production with time step.
			if ( i > 0 && j > 0 && i < xSize -1 && j < ySize - 1) {
				switch (id[i][j]) {
					case 0: // reflecting boundary
						break;
					case 2:// cross wall!
						for (int ss=1 ; ss < 4 ; ss+=2){
							k = id[i][j-2+ss];
							switch (k) {
								case 0: // reflecting boundary
									pentaY.A[j][ss] = 0.;
									break;
								case 1:	case 7:// cross - wall
									pentaY.A[j][ss] = -pde.sWall2Cross;
									pentaY.A[j][2] += pde.sWall2Cross;
									break;
								default:
									cerr << "Hel breekt los\n";
									break;
							}
						}
						break;
					case 1:	 // wall!
          case 7:
						//			if (i > 0){
						for (int ss=1 ; ss < 4 ; ss+=2){
							k = id[i][j-2+ss];
							switch (k) {
								case 0: // reflecting boundary
									pentaY.A[j][ss] = 0.;
									break;
								case 1: case 7: // wall - wall
									pentaY.A[j][ss] = -pde.sWall;
									pentaY.A[j][2] += pde.sWall;
									break;
								case 2:	// cross - wall
									pentaY.A[j][ss] = -pde.sCross2Wall;
									pentaY.A[j][2] += pde.sCross2Wall;
									break;
								case 3:
								case 5:
									pentaY.A[j][ss] = -pde.sWedgeMid2Wall;
									pentaY.A[j][2] += pde.sWedgeMid2Wall;
									break;
								case 4:
								case 6:
									pentaY.A[j][ss] = -pde.sWedgeSide2Wall;
									pentaY.A[j][2] += pde.sWedgeSide2Wall;
									break;
								default: // transport!
                  if (p.cellPars[k].Pout[3-ss] > ZERO_CUTOFF){
                    pentaY.A[j][ss] = -pde.sTr2Wall * p.cellPars[k].Pout[3-ss]; // ss==3 (north=0) || ss==1 (south=2)
                  }
                  /*
									if (ss == 3) {
                    //if (p.PoutNorth[k] > ZERO_CUTOFF){
                      //pentaY.A[j][3] = -pde.sTr2Wall * p.PoutNorth[k];
                    //}
                    if (p.cellPars[k].Pout[0] > ZERO_CUTOFF){
                      pentaY.A[j][3] = -pde.sTr2Wall * p.cellPars[k].Pout[0];
                    }
                  }
									else
                    //if (p.PoutSouth[k] > ZERO_CUTOFF){
                      //pentaY.A[j][1] = -pde.sTr2Wall * p.PoutSouth[k];
                    //}
                    if (p.cellPars[k].Pout[2] > ZERO_CUTOFF){
                      pentaY.A[j][1] = -pde.sTr2Wall * p.cellPars[k].PoutSouth[2];
                    } */
									//pentaY.A[j][2] += pde.sTr2Wall * p.Pin[k]; 
									pentaY.A[j][2] += pde.sTr2Wall * p.cellPars[k].Pin; 
									break;
							}
						}
						break;
					case 3:
					case 5:
						for (int ss=1 ; ss < 4 ; ss+=2){
							k = id[i][j-2+ss];
							switch (k) {
								case 0: // reflecting boundary
									pentaY.A[j][ss] = 0.;
									break;
								case 1: case 7:// wedge - wall
									pentaY.A[j][ss] = -pde.sWall2WedgeMid;
									pentaY.A[j][2] += pde.sWall2WedgeMid;
									break;
								case 3:
								case 5:
									pentaY.A[j][ss] = -pde.sWedge2Wedge;
									pentaY.A[j][2] += pde.sWedge2Wedge;
									break;
								default:  // transport to cell (NB: no check for 2, 4, 6 errors)
										pentaY.A[j][ss] = -pde.sTr2Wedge * p.cellPars[k].Pout[3-ss]; // ss==1 (south=2) || ss==3 (north=0)
                  /*
									if (ss == 3 )
										//pentaY.A[j][3] = -pde.sTr2Wedge * p.PoutNorth[k];
										pentaY.A[j][3] = -pde.sTr2Wedge * p.cellPars.Pout[0];
									else
										//pentaY.A[j][1] = -pde.sTr2Wedge * p.PoutSouth[k];
										pentaY.A[j][1] = -pde.sTr2Wedge * p.cellPars.Pout[2];*/
									//pentaY.A[j][2] += pde.sTr2Wedge * p.Pin[k]; 
									pentaY.A[j][2] += pde.sTr2Wedge * p.cellPars[k].Pin; 
									break;
							}
						}
						break;
					case 4:
					case 6:
						for (int ss=1 ; ss < 4 ; ss+=2){
							k = id[i][j-2+ss];
							switch (k) {
								case 0: // reflecting boundary
									pentaY.A[j][ss] = 0.;
									break;
								case 1: case 7:// wedge - wall
									pentaY.A[j][ss] = -pde.sWall2WedgeSide;
									pentaY.A[j][2] += pde.sWall2WedgeSide;
									break;
								case 4:
								case 6:
									pentaY.A[j][ss] = -pde.sWedge2Wedge;
									pentaY.A[j][2] += pde.sWedge2Wedge;
									break;
								default:  // transport to cell (NB: no check for 2, 3, 5 errors)
									cerr << "De enge Y-ziekte!\n";
									break;
							}
						}
						break;
					default: // cell!
						for (int ss=1 ; ss < 4 ; ss+=2){
							switch (id[i][j-2+ss]) {
								case 0: // reflecting boundary
									pentaY.A[j][ss] = 0.;
									break;
                case 7:
									k = id[i][j];
                  if (ss == 3) {
                    //if ( j < ySize -2 && id[i][j+2] >= FIRST_CELL_ID && p.QSouth[k] > ZERO_CUTOFF ) {
                    if ( j < ySize -2 && (kN=id[i][j+2]) >= FIRST_CELL_ID && p.cellPars[k].q[kN] > ZERO_CUTOFF ) {
                      //pentaY.A[j][4] = -pde.sTrCellCell * p.QSouth[k];
                      //pentaY.A[j][2] += pde.sTrCellCell * p.QSouth[k];
                      pentaY.A[j][4] = -pde.sTrCellCell * p.cellPars[k].q[kN];
                      pentaY.A[j][2] += pde.sTrCellCell * p.cellPars[k].q[kN];
                    }
                  }
                  else {
                    if ( j > 1 && (kN=id[i][j-2]) >= FIRST_CELL_ID  && p.cellPars[k].q[kN] > ZERO_CUTOFF ) {
                      //pentaY.A[j][0] = -pde.sTrCellCell * p.QNorth[k];
                      //pentaY.A[j][2] += pde.sTrCellCell * p.QNorth[k];
                      pentaY.A[j][0] = -pde.sTrCellCell * p.cellPars[k].q[kN];
                      pentaY.A[j][2] += pde.sTrCellCell * p.cellPars[k].q[kN];
                    }
                  }
                  // break missing on purpose
                case 1:	case 3: case 4: case 5: case 6: // transport!
                  k = id[i][j];
                  pentaY.A[j][2] += pde.sTr2Cell * p.cellPars[k].Pout[ss-1];
                  // ss=3 (south=2) || ss==1 (north=0)
                  /*if (ss == 3)
										//pentaY.A[j][2] += pde.sTr2Cell * p.PoutSouth[k];
										pentaY.A[j][2] += pde.sTr2Cell * p.cellPars[k].Pout[2];
									else
										//pentaY.A[j][2] += pde.sTr2Cell * p.PoutNorth[k];
										pentaY.A[j][2] += pde.sTr2Cell * p.cellPars[k].Pout[0];*/
									//pentaY.A[j][ss] = -pde.sTr2Cell * p.Pin[k]; 
									pentaY.A[j][ss] = -pde.sTr2Cell * p.cellPars[k].Pin; 
									break;
								case 2:
									cerr << "Great misery!\n";
									break;
								default:  // cell - cell
									pentaY.A[j][ss] = -pde.sCell;
									pentaY.A[j][2] += pde.sCell;
									break;
							}
						}
						break;
				}
				//if (j > 0 && j < ySize - 1 ) { // don't change boundary
				switch(id[i][j]) {
					case 0: // reflecting boundary
						break;
					case 1:	case 7: // wall
						//if (j > 0 ) {
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	case 7: // wall - wall
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWall *pde.decayWall;
									break;
								case 2: // wall - cross
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sCross2Wall *pde.decayWall;
									break;
								case 3: case 5:  // wall - Side
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWedgeSide2Wall *pde.decayWall;
									break;
								case 4: case 6:  // wall - Mid
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWedgeMid2Wall *pde.decayWall;
									break;
								default: // transport!
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wall *p.cellPars[k].Pout[2+ss] - gridNew.conc[i][j] *pde.sTr2Wall * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); // ss=-1 (east=1) or ss=1 (west=3)
                  /*
									if (ss > 0)
										//conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wall *p.PoutWest[k] - gridNew.conc[i][j] *pde.sTr2Wall * p.Pin[k]) * pde.decayTransport[k];
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wall *p.cellPars[k].Pout[3] - gridNew.conc[i][j] *pde.sTr2Wall * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay);
									else
										//conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wall *p.PoutEast[k] - gridNew.conc[i][j] *pde.sTr2Wall * p.Pin[k]) * pde.decayTransport[k];
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wall *p.cellPars[k].Pout[1] - gridNew.conc[i][j] *pde.sTr2Wall * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); */
									break;
							}
						}
						break;
					case 2:
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	 case 7: // cross - wall
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWall2Cross *pde.decayWall;
									break;
							}
						}
						break;
					case 3: case 5:
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	case 7: // wedge - wall
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWall2WedgeSide * pde.decayWall;
									break;
								case 3: case 5:	 // wedge - wedge
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWedge2Wedge * pde.decayWall;
									break;
								default: // transport!
									cerr << "Unspeakably awful adversy in the other direction\n";
                  conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.cellPars[k].Pout[1-ss] - gridNew.conc[i][j] *pde.sTr2Wedge * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); // ss=-1 (south=2) || ss=1 (north=0)
                  /*
									if (ss > 0)
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.PoutNorth[k] - gridNew.conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];
									else
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.PoutSouth[k] - gridNew.conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];*/
									break;
							}
						}
						break;
					case 4: case 6:
						for (int ss=-1 ; ss < 2 ; ss+=2){
							k = id[i+ss][j];
							switch (k) {
								case 0: // reflecting boundary
									break;
								case 1:	case 7: // wedge - wall
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWall2WedgeMid * pde.decayWall;
									break;
								case 4: case 6:	 // wedge - wedge
									cerr << "The pain! The horror! It spentakes again!\n";
									conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sWedge2Wedge * pde.decayWall;
									break;
								default: // transport!
                  conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.cellPars[k].Pout[2+ss] - gridNew.conc[i][j] *pde.sTr2Wedge * p.cellPars[k].Pin) * pde.decayTransport(p.cellPars[k].decay); // ss=-1 (east=1) || ss=1 (west=3)
									/*if (ss > 0)
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.PoutWest[k] - gridNew.conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];
									else
										conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Wedge *p.PoutEast[k] - gridNew.conc[i][j] *pde.sTr2Wedge * p.Pin[k]) * pde.decayTransport[k];*/
									break;
							}
						}
						break;
					default: // cell
						for (int ss=-1 ; ss < 2 ; ss+=2){
							switch (id[i+ss][j]) {
								case 0: // reflecting boundary
									break;
                case 7:
                  // assuming good grid: 7 only occurring between two cell pixels
									k = id[i][j];
                  if ((ss > 0 && i+2 < xSize) || (ss < 0 && i > 1 )){
                    kN=id[i+2*ss][j]; 
                    if (kN >= FIRST_CELL_ID) {
                      conc[i][j] += p.cellPars[k].q[kN]*(((gridNew.conc[i+2*ss][j] - gridNew.conc[i][j]) * pde.sTrCellCell ) * pde.decayCell(0.5*(p.cellPars[k].decay + p.cellPars[kN].decay)) ) ;
                    }
                  }
                  /*
                     if (ss > 0 && i+2 < xSize) {
                     if (id[i+2*ss][j] >= FIRST_CELL_ID)
                     conc[i][j] += p.QEast[k]*(((gridNew.conc[i+2*ss][j] - gridNew.conc[i][j]) * pde.sTrCellCell ) * (pde.decayCell[k] + pde.decayCell[id[i+2*ss][j]])*0.5 ) ;
                     }
                     else if (ss < 0 && i > 1 ){
                     if (id[i+2*ss][j] >= FIRST_CELL_ID)
                     conc[i][j] += p.QWest[k]*(((gridNew.conc[i+2*ss][j] - gridNew.conc[i][j]) * pde.sTrCellCell ) * (pde.decayCell[k] + pde.decayCell[id[i+2*ss][j]])*0.5 ) ;
                     }*/
                  // break missing on purpose.
                case 1:	case 3: case 4: case 5: case 6: // transport! // no check: 2 = disaster.
                  k = id[i][j];
                  conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Cell *p.cellPars[k].Pin - gridNew.conc[i][j] *pde.sTr2Cell * p.cellPars[k].Pout[2-ss]) * pde.decayTransport(p.cellPars[k].decay); // ss=-1 (west=3) || s=1 (east=1)
                  /*
                  if (ss > 0)
                    conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Cell *p.Pin[k] - gridNew.conc[i][j] *pde.sTr2Cell * p.PoutEast[k]) * pde.decayTransport[k];
                  else
                    conc[i][j] += (gridNew.conc[i+ss][j] *pde.sTr2Cell *p.Pin[k] - gridNew.conc[i][j] *pde.sTr2Cell * p.PoutWest[k]) * pde.decayTransport[k];*/
                  break;
                default: // cell - cell
                  //conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sCell * pde.decayCell[k];
                  conc[i][j] += (gridNew.conc[i+ss][j] - gridNew.conc[i][j]) *pde.sCell * pde.decayCell(p.cellPars[k].decay);
                  break;
              }
            }
            break;
        }
        }
        //else {
        //pentaY.A[j][0] = 0.;
        //pentaY.A[j][2] = 0.;
        //}
        }

        //for (int xxj = 0 ; xxj < ySize ; xxj++){
        //if (abs(pentaY.A[xxj][0] +pentaY.A[xxj][1] +  pentaY.A[xxj][2] - 1 ) > ZERO_CUTOFF)
        //cerr << "pentaY error: i=" << i << "; j=" << xxj << "; id=" << id[i][xxj] <<   "; pentaY=" <<pentaY.A[xxj][0] +pentaY.A[xxj][1] +  pentaY.A[xxj][2] - 1 << " should be: " << pde.sTrCellCell * p.QSouth[11] << "\n";
        //}

#ifdef DBG_SHOW_MATRIX
for (int ik=0 ; ik < ySize  ; ik++) {
 cerr << ik << " " << pentaY.A[ik][0] << " " << pentaY.A[ik][1] << " " << pentaY.A[ik][2] << " " << pentaY.A[ik][3] << " " << pentaY.A[ik][4]  << " " << gridNew.conc[i][ik] << "\n";
}
if (i == 2) {
for (int ik=0 ; ik < ySize  ; ik++) {
  cerr << "yCheck1 " << ik<< " " << " " << " " << conc[i][ik] - gridNew.conc[i][ik]  << "\n";
}
}
#endif

#ifdef BOOKKEEPING_CONC
		pentaY.solveUpdateConc(conc, i, dir_y, id, p,0); 
#else
		pentaY.solve(conc, i, dir_y, 0); 
#endif


#ifdef DBG_SHOW_MATRIX
if (i == 2) {
for (int ik=0 ; ik < ySize  ; ik++) {
  cerr << "yCheck2 " << ik<< " " << " " << " " << conc[i][ik] - gridNew.conc[i][ik]  << " " << conc[i][ik] << "\n";
}
}
#endif

	}


#ifdef BOOKKEEPING_CONC
for (k=FIRST_CELL_ID ; k<=p.nCellIDs; k++ ) {
  p.cellPars[k].conc /= p.cellPars[k].nX*p.cellPars[k].nY;
}
#endif


#ifdef DBG_CHECK_ALL
for(i=0; i<xSize; i++){
  for(j=0; j<ySize; j++)
    cerr << "i,j,x: " << i << " " << j << " " << conc[i][j] << "\n" ; 
    if (abs(testgrid[i][j] - gridNew.conc[i][j]) > ZERO_CUTOFF )
      cerr << "Illegal write to gridNew.conc in function Grid::diffuseProduceDecayADI (y implicit). i = " << i << "; j = " << j << "\n";
}
for(i=0; i<xSize; i++)
  delete [] testgrid[i];
delete testgrid;  
#endif

	return true;
}

bool Grid::diffuseFTCS(Parameters & p, Grid & gridNew,  PDEconstants & pde ){
	int i,j;
	pair<double, double> r;
	for(i=0; i<xSize; i++){
		for(j=0; j<ySize; j++){
			gridNew.conc[i][j] = conc[i][j];
		}
	}
	for(i=0; i<xSize; i++){
		for(j=0; j<ySize; j++){
			if (id[i][j]) {
				if (i < xSize - 1) {
					r = findRateComplete(i, j, dir_x, p, pde);
					if (i > 0 && j > 0 && j < ySize - 1) // don't change boundary
						gridNew.conc[i][j] += r.first ;
					if (i < xSize - 2 && j > 0 && j < ySize -1 ) // don't change boundary
						gridNew.conc[i+1][j] += r.second ; 
				}
				if (j < ySize - 1) {
					r = findRateComplete(i, j, dir_y, p, pde);
					//cout << "rates: " << r.first << '\t' << r.second << '\n';
					if (i > 0 && i < xSize - 1 && j > 0) // don't change boundary
						gridNew.conc[i][j] += r.first ;
					if (i > 0 && i < xSize - 1 && j < ySize - 2 ) // don't change boundary
						gridNew.conc[i][j+1] += r.second ; 
				}
			}
		}
	}
	return true;
}

pair<double,double> Grid::findRateComplete(int i, int j, Direction dir, Parameters & p, PDEconstants & pde){
	int id1, id2;
	double baseRate;
	double conc1, conc2;
	id1 = id[i][j];
	conc1= conc[i][j];
	if (dir == dir_x){
		id2 = id[i+1][j];
		conc2 = conc[i+1][j];
	}
	else{ 
		id2 = id[i][j+1];
		conc2 = conc[i][j+1];
	}
	if (id1*id2 == 0){
		//cout << "id1 " << id1 << "\tid2 " << id2 << "\t(i,j): (" << i << "," << j << ")\n";
		return make_pair(0., 0.);
	}
	if (id1 == id2){
		if (id1 == 1 || id1 == 7 ) // diffusion within wall (permeable wall (7) has same size as regular wall (1))
			//baseRate = p.timeStep * p.Dwall * p.invSquarePointLength * (conc2 - conc1);
			baseRate = pde.sWall * (conc2 - conc1);
		else if ( id1 < FIRST_CELL_ID ) {
			cerr << "invalid grid! " << id1 << ", " << id2 << "\n";
			exit(22121);
		}
		else // diffusion within cell
			//baseRate = p.timeStep * p.D * p.invSquarePointLength * (conc2 - conc1);
			baseRate = pde.sCell * (conc2 - conc1);
		//cout << " Grid::findRateComplete - rates: " << baseRate << ", " <<- baseRate << '\n';
		return make_pair(baseRate, - baseRate);
	}
	else if (id1 == 1 || id1 == 7){
		if (id2 == 2)  {
			baseRate = (conc2 - conc1);
			return make_pair(baseRate*pde.sCross2Wall, - baseRate*pde.sWall2Cross);
		}
		else if (id2 == 3 || id2 == 5) {
			if (dir == dir_x) { // sideways
				baseRate = (conc2 - conc1);
				return make_pair(baseRate*pde.sWedgeSide2Wall, - baseRate*pde.sWall2WedgeSide);
			}
			else { // dir_y
				baseRate = (conc2 - conc1);
				return make_pair(baseRate*pde.sWedgeMid2Wall, - baseRate*pde.sWall2WedgeMid);
			}
		}
		else if (id2 == 4 || id2 == 6) {
			if (dir == dir_x) { // head on
				baseRate = (conc2 - conc1);
				return make_pair(baseRate*pde.sWedgeMid2Wall, - baseRate*pde.sWall2WedgeMid);
			}
			else { // dir_y
				baseRate = (conc2 - conc1);
				return make_pair(baseRate*pde.sWedgeSide2Wall, - baseRate*pde.sWall2WedgeSide);
			}
		}
		else if (id2 == 1 || id2 == 7 ) // diffusion within wall (permeable wall (7) has same size as regular wall (1))
		{
			baseRate = pde.sWall * (conc2 - conc1);
			return make_pair(baseRate, - baseRate);
		}
		else if ( id2 < FIRST_CELL_ID ) {
			cerr << "invalid grid! " << id1 << ", " << id2 << "\n";
			exit(22121);
		}

		else { // wall to cell
			double in, out;
			in = p.Pin[id2];
			if (dir == dir_x)
				out = p.PoutWest[id2];
			else // dir_y
				out = p.PoutNorth[id2];
			//baseRate = p.timeStep * (- conc1 * in + conc2 * out);
			//return make_pair(baseRate * p.invWallThickness, - baseRate * p.invPointLength);
			baseRate = (- conc1 * in + conc2 * out);
			if (id1 == 1) {
				return make_pair(baseRate * pde.sTr2Wall, - baseRate * pde.sTr2Cell);
			}
			else {// id1 == 7
				double Qthing = 0.;
				// assuming a good grid: cell (id > FIRST_CELL_ID) on both sides of permeable wall
				if (dir == dir_x){
					if ( i > 1){			
						Qthing = p.QWest[id2] * (conc[i-2][j] - conc2);
					}
				}
				else { // dir_y
					if ( j >1){			
						Qthing = p.QNorth[id2] * (conc[i][j-2] - conc2);
					}
				}
				return make_pair(baseRate * pde.sTr2Wall, - baseRate * pde.sTr2Cell + pde.sTrCellCell * Qthing);
			}
		}
	}
	else if (id2 == 1 || id2 == 7){
		if (id1 == 2)  {
			baseRate = (conc2 - conc1);
			return make_pair(baseRate*pde.sWall2Cross, - baseRate*pde.sCross2Wall);
		}
		else if (id1 == 3 || id1 == 5) {
			if (dir == dir_x) { // sideways
				baseRate = (conc2 - conc1);
				return make_pair(baseRate*pde.sWall2WedgeSide, - baseRate*pde.sWedgeSide2Wall);
			}
			else { // dir_y
				baseRate = (conc2 - conc1);
				return make_pair( baseRate*pde.sWall2WedgeMid, - baseRate*pde.sWedgeMid2Wall );
			}
		}
		else if (id1 == 4 || id1 == 6) {
			if (dir == dir_x) { // head on
				baseRate = (conc2 - conc1);
				return make_pair( baseRate*pde.sWall2WedgeMid, - baseRate*pde.sWedgeMid2Wall);
			}
			else { // dir_y
				baseRate = (conc2 - conc1);
				return make_pair(baseRate*pde.sWall2WedgeSide, - baseRate*pde.sWedgeSide2Wall);
			}
		}
		else if ( id1 < FIRST_CELL_ID ) {
			cerr << "invalid grid! " << id1 << ", " << id2 << "\n";
			exit(22121);
		}

		else { //wall to cell
			double in, out;
			in = p.Pin[id1];
			if (dir == dir_x)
				out = p.PoutEast[id1];
			else // dir_y
				out = p.PoutSouth[id1];
			//baseRate = p.timeStep * (- conc1 * out + conc2 * in);
			//return make_pair(baseRate * p.invPointLength, - baseRate * p.invWallThickness);
			baseRate = (- conc1 * out + conc2 * in);
			if (id2 == 1)
			{
				return make_pair(baseRate * pde.sTr2Cell, - baseRate * pde.sTr2Wall);
			}
			else { // id2 = 7
				double Qthing = 0.;
				// assuming a good grid: cell (id > FIRST_CELL_ID) on both sides of permeable wall
				if (dir == dir_x) {
					if ( i+2 < xSize){			
						Qthing = p.QEast[id1] * (conc[i+2][j] - conc1);
					}
				}
				else {// dir_y
					if ( j+2 < ySize){			
						Qthing = p.QSouth[id1] * (conc[i][j+2] - conc1);
					}
				}
				return make_pair( pde.sTrCellCell * Qthing + baseRate * pde.sTr2Cell, - baseRate * pde.sTr2Wall);
			}
		}
	}
	else if ( id1 < FIRST_CELL_ID && id2 >= FIRST_CELL_ID) {
		double in, out;
		in = p.Pin[id2];
		if (dir == dir_x) {
			out = p.PoutWest[id2];
			if ( id1 != 6 ) {
				cerr << "invalid grid! " << id1 << ", " << id2 << ", direction = " << dir << ", west\n";
				exit(22126);
			}
		}
		else { // dir_y
			out = p.PoutNorth[id2];
			if ( id1 != 3 ) {
				cerr << "invalid grid! " << id1 << ", " << id2 << ", direction = " << dir << ", north\n";
				exit(22123);
			}
		}
		baseRate = (- conc1 * in + conc2 * out);
		return make_pair(baseRate * pde.sTr2Wedge, - baseRate * pde.sTr2Cell);
	}
	else if ( id1 >= FIRST_CELL_ID && id2 < FIRST_CELL_ID) {
		double in, out;
		in = p.Pin[id1];
		if (dir == dir_x) {
			out = p.PoutEast[id1];
			if ( id2 != 4 ) {
				cerr << "invalid grid! " << id1 << ", " << id2 << ", direction = " << dir << ", east\n";
				exit(22124);
			}
		}
		else { // dir_y
			out = p.PoutSouth[id1];
			if ( id2 != 5 ) {
				cerr << "invalid grid! " << id1 << ", " << id2 << ", direction = " << dir << ", south\n";
				exit(22125);
			}
		}
		baseRate = (- conc1 * out + conc2 * in);
		return make_pair(baseRate * pde.sTr2Cell, - baseRate * pde.sTr2Wedge);

	}
	else if ( id1*id2 == 15 || id1*id2 == 24 ) { // 3-5 or 4-6
		baseRate = pde.sWedge2Wedge * (conc2 - conc1);
		return make_pair(baseRate, - baseRate);
	}
	else { // error
		cerr << "ERROR: Grid::findRateComplete - illegal neighbour combination or wrong call to function. i= " << i << ", j= " << j << "IDs: " << id1 << ", " << id2 << "\n";
		return make_pair(0,0);
	}
}

bool Grid::fixTypeID(Parameters & p) {
  int i,j;
  switch (p.inputType) {
    case in_id:
      for (i=0 ; i<p.xSize ; i++) {
        for (j=0 ; j < p.ySize ; j++){
          if (id[i][j] >= FIRST_CELL_ID) {
            if ((i==0 || id[i-1][j] < FIRST_CELL_ID)&& (j==0 || id[i][j-1] < FIRST_CELL_ID)) {
              p.cellPars[id[i][j]].fixSize(p,id,i,j);
            }
            else { 
              if (!(j > 0 && id[i][j-1] == id[i][j]) && !( i > 0 && id[i-1][j] == id[i][j])) {
                p.cellPars[id[i][j]].fixSize(p,id,i,j);
              }
            }
          }
        } 
      }
      break;
    case in_type:
      int ** tempID;
      int currentID;
      currentID=0;
      tempID= new int * [p.xSize];
      for (i=0 ; i< p.xSize; i++) {
        tempID[i] = new int [p.ySize];
        for (j=0 ; j<p.ySize; j++){
          tempID[i][j] = id[i][j];
        }
      }
      // assuming rectangular cells
      i=0;
      j=0;
      while (currentID < FIRST_CELL_ID) { // sacrifice a bit of memory for easier bookkeeping (ugly..)
        currentID++;
        p.cellPars.push_back(CellPars());
      }
      for (i=0 ; i<p.xSize ; i++) {
        for (j=0 ; j < p.ySize ; j++){
          if (id[i][j] >= FIRST_CELL_ID) {
            if ((i==0 || id[i-1][j] < FIRST_CELL_ID)&& (j==0 || id[i][j-1] < FIRST_CELL_ID)) {
              tempID[i][j]= currentID++;
              p.cellPars.push_back(CellPars(id[i][j],p)); // TODO: new empty pars, calculate using default values (later)
            }
            else { 
              if (j > 0 && id[i][j-1] == id[i][j]) {
                tempID[i][j] = tempID[i][j-1];
              }
              else {
                if (i > 0 && id[i-1][j] == id[i][j]) {
                  tempID[i][j] = tempID[i-1][j];
                }
                else {
                  tempID[i][j]= currentID++;
                  p.cellPars.push_back(CellPars(id[i][j],p)); // TODO: new empty pars, calculate using default values (later)
                }
              }
            }
          }
        } 
      }
      p.nCellIDs=currentID-1;
      for (i=0 ; i<p.xSize ; i++) {
        for (j=0 ; j < p.ySize ; j++){
          if (id[i][j] >= FIRST_CELL_ID) {
            if ((i==0 || id[i-1][j] < FIRST_CELL_ID)&& (j==0 || id[i][j-1] < FIRST_CELL_ID)) {
              //currentID = tempID[i][j];
              p.cellPars[tempID[i][j]].fixNeighPars(p,tempID,i,j);
            }
            else { 
              if (!(j > 0 && id[i][j-1] == id[i][j]) && !( i > 0 && id[i-1][j] == id[i][j])) {
                p.cellPars[tempID[i][j]].fixNeighPars(p,tempID,i,j);
              }
            }
          }
        } 
      }

      for (i=0 ; i<p.xSize ; i++) {
        for (j=0 ; j < p.ySize ; j++){
          id[i][j] = tempID[i][j];
        } 
      }
      for (i=0 ; i<p.xSize ; i++ ) {
        delete [] tempID[i];
      }
      delete [] tempID;
      break;  
    default:
      cerr << "function Grid::fixTypeID: unknown inputType" << p.inputType << "\n";
      return false;
  }
  return true;
}

bool Grid::readFromFile(Parameters & p)
  // At the end, id[][] contains either ids or types. This has to be corrected afterwards.  (fixTypeID)
{
  ifstream inFile;
  string name;
  int i, j;
  switch (p.inputType) {
    case in_id:
      name=p.idFileName;
      inFile.open(p.idFileName.c_str());
      break;
    case in_type:
      name=p.typeFileName;
      inFile.open(p.typeFileName.c_str());
      cout << "using type\n";
      break;
    default:
      cerr << "Don't know what input to expect: " << p.inputType << "\n";
      exit (235);
      break;
  }
	string part;
	if (!inFile.good())
	{
		cerr << "Could not open cell ID file [" << name << "].\n";
		exit (33);
	}
	cout << "Reading cell ID file [" << name << "]\n";
	j = 0;
	while (inFile.good() )
	{
		if (!inFile.good()) break;
		// can't handle comments and other junk!
		if (j > p.ySize){
			cerr << "ID File longer than declared in parameter file. Please check files\n";
			exit (7743);
		}
		for (int i = 0; i < p.xSize; i++) 
		{
			inFile >> id[i][j];
		}
		j++; 
		getline(inFile, part);	// reads the remainder of the line
	}
	inFile.close();
	if (j < p.ySize) {
		cerr << "ID File shorter than declared in parameter file. Please check files.\n";
		exit (8843);
	}
	cout << "Finished reading cell ID file.\n";
	inFile.open(p.initConcFileName.c_str());
	if (!inFile.good())
	{
		cerr << "Could not open initial concentration file [" << p.initConcFileName << "].\n";
		exit (814);
	}
	cout << "Reading cell initial concentration file [" << p.initConcFileName << "]\n";
	j = 0;
	while (inFile.good() )
	{
		if (!inFile.good()) break;
		if (j > p.ySize){
			cerr << "Initial concentration File longer than declared in parameter file. Please check files\n";
			exit (7744);
		}
		// can't handle comments and other junk!
		for (int i = 0; i < p.xSize; i++) 
		{
			inFile >> conc[i][j];
		}
		j++; // don't check for bound on j: crash on purpose.
		getline(inFile, part);	// reads the remainder of the line
	}
	inFile.close();
	if (j < p.ySize) {
		cerr << "Initial concentration File shorter than declared in parameter file. Please check files.\n";
		exit (8844);
	}
	cout << "Finished reading initial concentration file.\n";
	return true;
}

bool Grid::writeToFileConc(Parameters & p){
  ofstream  of;
  of.open(string(p.outputDir + string("/gridInitConc.txt")).c_str());
  if (! of.is_open()){
    cerr << "Grid::writeToFileConc(Parameters & p) - problem opening file \n";
    exit(4432);
  }
  writeToFileConc(of);
  of.close();
  return true;
}

bool Grid::writeToFileConc(ofstream & of){
  int i,j;
  for (j=0; j<ySize; j++) {
    for (i=0; i<xSize; i++){
      of <<  conc[i][j] << '\t';
    }
    of << '\n';
  }
  return true;
}

bool Grid::writeToFileConc(ofstream & of, double time){
  of << "# time " << time << " s\n";
  writeToFileConc(of);
  return true;
}

bool Grid::writeToFileID(Parameters & p){
  ofstream  of;
  int i,j;
  of.open(string(p.outputDir + "/gridID.txt").c_str());
  if (! of.is_open()){
    cerr << "Grid::writeToFileID(Parameters & p) - problem opening file \n";
    exit(4432);
  }
  for (j=0; j<ySize; j++) {
    for (i=0; i<xSize; i++){
      of << id[i][j] << '\t';
    }
    of << '\n';
  }
  of.close();
  return true;
}

bool Grid::writeToFileType(Parameters & p){
  ofstream  of;
  int i,j;
  of.open(string(p.outputDir + "/gridType.txt").c_str());
  if (! of.is_open()){
    cerr << "Grid::writeToFileType(Parameters & p) - problem opening file \n";
    exit(4432);
  }
  for (j=0; j<ySize; j++) {
    for (i=0; i<xSize; i++){
      if (id[i][j] < FIRST_CELL_ID){
        of << id[i][j] << '\t';
      }
      else{
        of << p.cellPars[id[i][j]].type << '\t';
      }
    }
    of << '\n';
  }
  of.close();
  return true;
}

/******************* class PDEconstants ************************/
PDEconstants::PDEconstants(Parameters & p){
	double methodFactor;
	switch (p.diffusionType ){
		case d_FTCS:
			methodFactor=1.;
			break;
		case d_ADI:
		case d_ADIpenta:
			methodFactor=0.5;
			break;
		default:
			cerr << "PDEconstants::PDEconstants - Undefined diffusion type: " << p.diffusionType << "\n";
			exit(28255);
	}
	sCell = methodFactor * p.timeStep *  p.invSquarePointLength *p.D;  //(1-1)
	sWall = methodFactor * p.timeStep *  p.invSquarePointLength *p.Dwall; //(X-X)
	sTr2Cell = methodFactor * p.timeStep *  p.invPointLength ; // lacks the respective factor PoutXXX! // 1-6 -> X
	sTrCellCell = methodFactor * p.timeStep *  p.invPointLength ; // X <-> Xvia 7 
	sTr2Wall = methodFactor * p.timeStep *  p.invWallThickness ; // lacks a factor Pin! // X->1
	sTr2Wedge = methodFactor * p.timeStep * 2. * p.pointLength * p.invWallThickness / (p.wallThickness + p.pointLength) ; // X -> 3-6
	sWall2Cross = methodFactor * p.timeStep * 2. * p.Dwall * p.invWallThickness  /(p.wallThickness + p.pointLength); // 1->2
	sCross2Wall = methodFactor * p.timeStep * 2. * p.Dwall * p.invPointLength /(p.wallThickness + p.pointLength);  // 2->1
	sWall2WedgeSide = methodFactor * p.timeStep * 8. * p.Dwall / ((p.pointLength + p.wallThickness)*(3.*p.pointLength + p.wallThickness)); // 1->3 (from east and west), etc
	sWall2WedgeMid = methodFactor * p.timeStep * 4. * p.Dwall / (sqr(p.pointLength + p.wallThickness)); // 1->3 (from north), etc
	sWedgeSide2Wall = methodFactor * p.timeStep * 4. * p.Dwall * p.invPointLength /(3.*p.pointLength + p.wallThickness) ; // 3->1 (to east and west), etc
	sWedgeMid2Wall = methodFactor * p.timeStep * 2. * p.Dwall * p.invPointLength  /(p.wallThickness + p.pointLength);// 3->1 (to north), etc
	sWedge2Wedge = methodFactor * p.timeStep * 4. * p.Dwall / (sqr(p.pointLength + p.wallThickness)); // 3-5 and 4-6
	decayWall= 1. - methodFactor * p.timeStep * p.decayRateWall ;
  methodAlpha = methodFactor * p.timeStep ;
  decayProduction = methodAlpha ; 
  decayWallParameter = p.decayRateWall;
  //decayCell = new double [p.decayRateCell.size()];
  //decayTransport = new double  [p.decayRateCell.size()];
  //decayProduction = new double  [p.decayRateCell.size()];
  //for (int i = FIRST_CELL_ID; i < p.decayRateCell.size(); i++ ) {
    //decayCell[i] = 1. - methodFactor * p.timeStep * p.decayRateCell[i] ;
    //decayTransport[i] = 1. - methodFactor * p.timeStep * (p.decayRateCell[i] + p.decayRateWall) * 0.5 ;
    //decayProduction[i] = (1. - methodFactor * p.timeStep * 0.5 * p.decayRateCell[i] ) * methodFactor * p.timeStep ; // For production: in cells only! includes an extra factor methodFactor * p.timeStep.
  //}

	cout << "sCell: " << sCell << "\n";
	cout << "sWall: " << sWall << "\n";
	cout << "sTr2Cell: " << sTr2Cell << "\n";
	cout << "sTrCellCell: " << sTrCellCell << "\n";
	cout << "sTr2Wall: " << sTr2Wall << "\n";
	cout << "sTr2Wedge: " << sTr2Wedge << "\n";
	cout << "sWall2Cross: " << sWall2Cross << "\n";
	cout << "sCross2Wall: " << sCross2Wall << "\n";
	cout << "sWall2WedgeSide: " << sWall2WedgeSide << "\n";
	cout << "sWall2WedgeMid: " << sWall2WedgeMid << "\n";
	cout << "sWedgeSide2Wall: " << sWedgeSide2Wall << "\n";
	cout << "sWedgeMid2Wall: " << sWedgeMid2Wall << "\n";
	cout << "sWedge2Wedge: " << sWedge2Wedge << "\n";
	//cout << "decayCell[1]: " << decayCell[FIRST_CELL_ID + 1] << "\n";
	cout << "decayWall: " << decayWall << "\n";
	//cout << "decayTransport[1]: " << decayTransport[FIRST_CELL_ID + 1] << "\n";
	//cout << "decayProduction[1]: " << decayProduction[FIRST_CELL_ID + 1] << "\n";
	return;
}

double PDEconstants::decayCell(double decay) {
//decayCell[i] = 1. - methodFactor * p.timeStep * p.decayRateCell[i];
    return 1. - methodAlpha * decay;
}

double PDEconstants::decayTransport(double decay) {
    //decayTransport[i] = 1. - methodFactor * p.timeStep * (p.decayRateCell[i] + p.decayRateWall) * 0.5 ;
    return 1. - methodAlpha * (decay + decayWallParameter) * 0.5 ;
}

/* No longer has to be a function after fixing steady state bug
double PDEconstants::decayProduction(double decay) {
    //decayProduction[i] = (1. - methodFactor * p.timeStep * 0.5 * p.decayRateCell[i] ) * methodFactor * p.timeStep ; // For production: in cells only! includes an extra factor methodFactor * p.timeStep.
    return (1. - methodAlpha * 0.5 * decay ) * methodAlpha; // Results in reduced steady state values; should be: methodAlpha
}
*/

PDEconstants::~PDEconstants(void) {
  /*delete [] decayCell;
  delete [] decayTransport;
  delete [] decayProduction; */
  return;
}

/******************* class System ************************/
System::System(char * parFile){
  pars.readFromFile(parFile);
  pars.check();
  pars.process();
  init();
  return;
}

System::System(void){
  init();
  return;
}

bool System::init(void){
int i;
  gridA = new Grid(pars.xSize, pars.ySize, true);
  gridB = new Grid(pars.xSize, pars.ySize, false, gridA->id);
  gridA->readFromFile(pars);
  initializeOutput();
  gridA->fixTypeID(pars);
  gridA->writeToFileConc(pars);
  gridA->writeToFileID(pars);
  gridA->writeToFileType(pars);
  pde = new PDEconstants(pars);
  if (pars.diffusionType == d_ADI){
    triX = new TridiagonalEquation(pars.xSize, false, pars.useSkipList);
    triY = new TridiagonalEquation(pars.ySize, false, pars.useSkipList);
  }
  if (pars.diffusionType == d_ADIpenta  ){
    pentaX = new PentadiagonalEquation(pars.xSize, false);
    pentaY = new PentadiagonalEquation(pars.ySize, false);
  }
  time = 0;
  return true;
}

System::~System(void){
	delete gridA;
	delete gridB;
  if (triX != NULL) 
    delete triX;
  if (triY != NULL)
    delete triY;
  if (pentaX != NULL) 
    delete pentaX;
  if (pentaY != NULL)
    delete pentaY;
	return;
}

int System::stabilityCheck(){
	double stabilityCheck, x;
	int i;
  stabilityCheck = pars.D*pars.timeStep* sqr(pars.invPointLength);
  if (stabilityCheck > 0.25 && pars.diffusionType == d_FTCS ) {
		cout << "Expect stability issues: R inside cells = " << stabilityCheck << '\n';
		return 13;
  }
  else
    cout << "Stability: R inside cells = " << stabilityCheck << " (Should be < 0.25 for FTCS)\n";
  stabilityCheck = pars.Dwall*pars.timeStep* sqr(pars.invPointLength);
  if (stabilityCheck > 0.25&& pars.diffusionType == d_FTCS ){
    cout << "Expect stability issues: R inside walls = " << stabilityCheck << '\n';
    return 14;
  }
  else
    cout << "Stability: R inside walls = " << stabilityCheck << " (Should be < 0.25)\n";
  //x = max(pars.PoutSouth, pars.PoutNorth);
  x = 0.;
    for (i=2; i< pars.nCellTypes+2; i++){
      x = max(x, pars.PoutNorth[i]);
      x = max(x, pars.PoutEast[i]);
      x = max(x, pars.PoutSouth[i]);
      x = max(x, pars.PoutWest[i]);
    }
  stabilityCheck = x*pars.timeStep* pars.invPointLength;
  if (stabilityCheck > 0.25&& pars.diffusionType == d_FTCS ){
    cout << "Expect stability issues: R transport cells = " << stabilityCheck << '\n';
    return 15;
  }
  else
    cout << "Stability: R transport cells = " << stabilityCheck << " (Should be < 0.25)\n";
    x = 0.;
    for (i=2; i< pars.nCellTypes+2; i++){
      x = max(x, pars.Pin[i]);
    }
  stabilityCheck = x*pars.timeStep / pars.wallThickness;
  if (stabilityCheck > 0.25&& pars.diffusionType == d_FTCS ){
    cout << "Expect stability issues: R transport walls = " << stabilityCheck << '\n';
    return 16;
  }
  else
    cout << "Stability: R transport walls = " << stabilityCheck << " (Should be < 0.25)\n";
	return 0;
}

int System::run(void){
  int i;
  phase = 0;
  intStopTime = int(pars.stopTime/pars.timeStep);
  intMeasureTime = int(pars.measureTime/pars.timeStep);
  cout << "Measurements: every " << intMeasureTime << " timesteps untill t = " << intStopTime << '\n';
	//pars.calculateSteadyStateNoDecay();
	i = stabilityCheck();
	if (i){
		return(i);
	}
  pars.writeToFile();
  gridNew =  gridB;
  gridOld =  gridA;

  for (i=0; i < intStopTime ; i++){
    if (pars.diffusionType == d_FTCS){ // else: ADI
      if (phase) {
        gridNew =  gridA;
        gridOld =  gridB;
      }
      else {
        gridNew =  gridB;
        gridOld =  gridA;
      }
      phase ^= 1;
    }
    //gridOld->decay(pars);
    gridOld->diffuse(pars,*gridNew, *pde, *triX, *triY, *pentaX, *pentaY);
    time = (i+1) * pars.timeStep;
    if (i % intMeasureTime == intMeasureTime -1) {
      if (pars.diffusionType == d_FTCS) 
        (*gridNew).writeToFileConc(measurementFile, time);
      else // ADI
        (*gridOld).writeToFileConc(measurementFile, time);
      if (pars.measureCellPars) {
        pars.writeCellPars(time);
      }
      cout << "Measurement at t=" << time << "\n";
    }
  }
  if ( i % intMeasureTime != intMeasureTime -1 ) {
    if (pars.diffusionType == d_FTCS) 
      (*gridNew).writeToFileConc(measurementFile, time);
    else // ADI
      (*gridOld).writeToFileConc(measurementFile, time);
    if (pars.measureCellPars) {
      pars.writeCellPars(time);
    }
  }
  measurementFile.close();
  return 0;
}

bool System::initializeOutput(void){
  int i = mkdir(pars.outputDir.c_str(), 0777);
  if (i)
  {
    cerr << "ERROR: creating output directory " << pars.outputDir << " ; " << strerror(i) << "\n";
    exit(-1);
  }
  measurementFile.open(string(pars.outputDir + string("/measurements.dat")).c_str());
  if (!measurementFile.is_open())
  {
    cout << "ERROR: cannot open file for output (measurements)\n";
    exit(-1);
  }
  return true;
}

/****************** class Parameters ********************/
string BoundaryTypeText[] = {"northWallSouthInflux", "northWallSouthWall"};
string DiffusionTypeText[] = {"FTCS", "ADI", "ADIpenta"};
string InputTypeText[] = {"type", "id"};


Parameters::Parameters(void):
  pointLength (1.),
  nCellTypes (20), 
  nCellIDs (0), 
  xSize (3),
  ySize (3),
  wallThickness (0.2), // microns
  timeStep (0.0008) , //seconds
  stopTime  (1200.), //seconds
  measureTime  (30.), //seconds
  measureCellPars(false),
	diffusionType( d_FTCS ),
  //Pin (NULL),
  //PoutNorth(NULL),
  //PoutEast(NULL),
  //PoutSouth(NULL),
  //PoutWest(NULL),
  D  (300.) ,    // micron ^2 / second
  Dwall  (60.) ,    // micron ^2 / second
  decayRateWall (0.0000),  // /second
	outputDir("data"),
  typeFileName(""),
  idFileName(""),
  initConcFileName("gridInitConc.txt")
{ 
  invPointLength = 1./pointLength;
  invSquarePointLength = sqr(invPointLength);
  invWallThickness = 1./wallThickness;
  return;
}

Parameters::~Parameters(void){
	return;
}


template<class T> inline void loadParam(bool& recognized, ifstream& file, string& id, const char* tag, T& target)
{
	if (!recognized)
	{
		if (id == tag)
		{
			file >> target;
			cout << "Set " << tag << " : " << target << "\n";
			recognized = true;
		}
	}
	return;
}	

template<class T> inline void loadParamComplex(bool& recognized, ifstream& file, string& id, const char* tag, T& target, int n)
{
	if (!recognized)
	{
		if (id == tag)
		{
      //target = new T[n];
      cout << "Set " << tag << " : " ;
      for (int i = 0; i < n; i++) 
      {
        file >> target[i];
        cout << target[i] << "  " ;
      }
      cout << "\n";
			recognized = true;
		}
	}
	return;
}

template<class T> inline void loadParamEnumText(bool& recognized, ifstream& file, string& id, const char* tag, T& target, string* compareList, T compareCount)
{
	if (!recognized)
	{
		if (id == tag)
		{
			int i = 0;
			string temp;
			file >> temp;
			while(i<compareCount)
			{
				if (temp == compareList[i])
				{
					target = (T)i;
					break;
				}
				i++;
			}
			if (i == compareCount)
			{
				cerr << "ERROR: No valid value for " << tag << ": " << temp << "\n";
				exit(-1);
			}
			cout << "Set " << tag << " : " << target << " (" << temp << ")\n";
			recognized = true;
		}
	}
	return;
}
	
void Parameters::loadParamCellPars(bool & recognized, ifstream & file, string & id, const char * tag, int & nCurrent) {
  int i;
  double x;
	if (!recognized)
	{
		if (id == tag)
		{
      file >> i ; 
      if (i == nCurrent) {
      cout << "Set " << tag << " " << nCurrent  << " : " ;
      file >> x;
      Pin.push_back(x);
      cout << Pin.back() << "  " ;
      file >> x;
      PoutNorth.push_back(x);
      cout << PoutNorth.back() << "  " ;
      file >> x;
      PoutEast.push_back(x);
      cout << PoutEast.back() << "  " ;
      file >> x;
      PoutSouth.push_back(x);
      cout << PoutSouth.back() << "  " ;
      file >> x;
      PoutWest.push_back(x);
      cout << PoutWest.back() << "  " ;
      file >> x;
      Production.push_back(x);
      cout << Production.back() << "  " ;
      file >> x;
      decayRateCell.push_back(x);
      cout << decayRateCell.back() << "  " ;
      file >> x;
      QNorth.push_back(x);
      cout << QNorth.back() << "  " ;
      file >> x;
      QEast.push_back(x);
      cout << QEast.back() << "  " ;
      file >> x;
      QSouth.push_back(x);
      cout << QSouth.back() << "  " ;
      file >> x;
      QWest.push_back(x);
      cout << QWest.back() << "  " ;
      cout << "\n";
      nCurrent++;
      if (nCurrent > nCellTypes+3){
        cerr << "ERROR: Function Parameters::loadParamCellPars: more cell types defined than declared. Check files.\n";
        exit(2774);
      }
      }
      else{
        cerr << "ERROR: Function Parameters::loadParamCellPars: Cell Number ("<<i<<") does not match counter ("<< nCurrent <<").\n";
        exit(2884);
      }
			recognized = true;
		}
	}
	return;
}

bool Parameters::readFromFile(char* fileName, bool initialRun)
{
  ifstream parFile;
  parFile.open(fileName);
  if (!parFile.good())
  {
    cerr << "Could not open parameter file [" << fileName << "].\n";
    return false;
  }

  cout << "Reading parameter file [" << fileName << "]\n";
  string id;
  bool recognized;
  int currentCell;

  while (parFile.good() )
  {
    parFile >> id;
    if (!parFile.good()) break;
    if (id[0] == '#')  // if not a comment....
      getline(parFile,id);
    else
    {
      recognized = false;
      if (initialRun)
      {
        loadParam(recognized, parFile, id, "nCellTypes", nCellTypes);	
        if (recognized){
          Pin.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          Pin.assign(FIRST_CELL_ID,0.);
          PoutNorth.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          PoutNorth.assign(FIRST_CELL_ID,0.);
          PoutEast.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          PoutEast.assign(FIRST_CELL_ID,0.);
          PoutSouth.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          PoutSouth.assign(FIRST_CELL_ID,0.);
          PoutWest.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          PoutWest.assign(FIRST_CELL_ID,0.);
          QNorth.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          QNorth.assign(FIRST_CELL_ID,0.);
          QEast.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          QEast.assign(FIRST_CELL_ID,0.);
          QSouth.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          QSouth.assign(FIRST_CELL_ID,0.);
          QWest.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          QWest.assign(FIRST_CELL_ID,0.);
          Production.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          Production.assign(FIRST_CELL_ID,0.);
          decayRateCell.reserve((nCellTypes+FIRST_CELL_ID+1) * sizeof(double));
          decayRateCell.assign(FIRST_CELL_ID,0.);
          currentCell = FIRST_CELL_ID;
        }
        loadParam(recognized, parFile, id, "xSize", xSize);	
        loadParam(recognized, parFile, id, "ySize", ySize);	
        loadParam(recognized, parFile, id, "pointLength", pointLength);	
        loadParam(recognized, parFile, id, "wallThickness", wallThickness);	
        if (!recognized)
        {
          if (nCellTypes){
            loadParamCellPars(recognized, parFile, id, "cell", currentCell);	
          }
        }
      }
	loadParamEnumText<DiffusionType>(recognized, parFile, id, "diffusionType", diffusionType, DiffusionTypeText, d_COUNT_LAST);
	loadParamEnumText<InputType>(recognized, parFile, id, "inputType", inputType, InputTypeText, in_COUNT_LAST);
      loadParam(recognized, parFile, id, "outputDir", outputDir);	
      loadParam(recognized, parFile, id, "initConcFileName", initConcFileName);	
      loadParam(recognized, parFile, id, "idFileName", idFileName);	
      loadParam(recognized, parFile, id, "typeFileName", typeFileName);	
      loadParam(recognized, parFile, id, "cellParFile", cellParFile);	
      loadParam(recognized, parFile, id, "timeStep", timeStep);	
      loadParam(recognized, parFile, id, "stopTime", stopTime);	
      loadParam(recognized, parFile, id, "measureTime", measureTime);	
      loadParam(recognized, parFile, id, "measureCellPars", measureCellPars);	
      loadParam(recognized, parFile, id, "D", D);	
      loadParam(recognized, parFile, id, "Dwall", Dwall);	
      //loadParam(recognized, parFile, id, "decayRateCell", decayRateCell);	
      loadParam(recognized, parFile, id, "decayRateWall", decayRateWall);	
      loadParam(recognized, parFile, id, "useSkipList", useSkipList);	
      if (!recognized)
      {
        cerr << "Parameter not recognized: " << id << "\n";	 
      }
      getline(parFile, id);	// reads the remainder of the line
    }
  }
  parFile.close();
  cout << "Finished loading parameters.\n";
  return true;
}

bool Parameters::check(void){
	int i;
	return true;	
}

bool Parameters::process(void){
  //pointLength=1./invPointLength;
  invPointLength=1./pointLength;
  invSquarePointLength = sqr(invPointLength);
  invWallThickness = 1./wallThickness;
	cout << "Wall: " << wallThickness << " (inv: " << invWallThickness << "); cell: " << pointLength << "(inv: " << invPointLength << ")\n";
  if (inputType == in_id) {
    ifstream cells;
    string temp;
    int currentCell;
    int t_id, t_type, t_nNeigh;
    double t_prod, t_decay, t_Pin, t_PoutN, t_PoutE, t_PoutS, t_PoutW;
    pair<int,double> t_q;
    currentCell=0;
    while (currentCell < FIRST_CELL_ID) {
      cellPars.push_back(CellPars());
        currentCell++;
    }
    currentCell--;
    cells.open(cellParFile.c_str());
    if (!cells.good())
    {
      cerr << "Could not open cell parameter file [" << cellParFile << "].\n";
      return false;
    }
    cout << "Reading cell parameter file [" << cellParFile << "]\n";
    while ( cells.good()){
      cells >> temp;
      if ( !cells.good() ) break; 
      if ( temp[0] == '#' )  // skip comments
        getline(cells,temp);
      else{
        currentCell++;
        //o << "ID  type  Production  decay  Pin  Pout(N)  Pout(E)  Pout(S)  Pout(W)  #neigh  q(pairs: id,value)\n";
        if (to_str(currentCell) != temp ) {
          cerr << "Error reading cellPars: expecting cell " << currentCell << ", but found " << temp << "\n";
        }
        cells >> t_type;
        cells >> t_prod;
        cells >> t_decay;
        cells >> t_Pin;
        cells >> t_PoutN;
        cells >> t_PoutE;
        cells >> t_PoutS;
        cells >> t_PoutW;
        cells >> t_nNeigh;
        cellPars.push_back(CellPars(t_type,t_prod,t_decay,t_Pin,t_PoutN,t_PoutE,t_PoutS,t_PoutW));
        for (int i = 0; i< t_nNeigh; i++ ) {
          cells >> t_q.first;
          cells >> t_q.second;
          cellPars[currentCell].q[t_q.first] = t_q.second;
        }
        //cout << "Read cell " << currentCell << ": " << cellPars[currentCell] << '\n';
        getline(cells,temp); // trash remainder of line
      }
    }
    cells.close();
    cout << "Finished reading cell parameter file [" << cellParFile << "]\n";
    if (nCellIDs) { 
      if (nCellIDs != currentCell  ) {
         cerr << "Error reading cell parameter file: unexpected number of cells: " << currentCell << " (expecting " << nCellIDs << ")\n";
}
    }
    nCellIDs = currentCell ;
  }
  return true;
}


bool Parameters::writeToFile(void){
  ofstream  of;
  of.open(string(outputDir + "/parameters.txt").c_str());
  of << "outputDir\t" << outputDir << '\n';
  of << "initConcFileName\t" << initConcFileName << '\n';
  of << "idFileName\t" << idFileName << '\n';
  of << "typeFileName\t" << typeFileName << '\n';
  of << "cellParFile\t" << cellParFile << '\n';
  of << "nCellTypes\t" <<   nCellTypes  << '\n';
  of << "nCellIDs\t" <<   nCellIDs  << '\n';
  of << "xSize\t" <<   xSize  << '\n';
  of << "ySize\t" <<   ySize  << '\n';
	//of << "invPointLength\t" <<   invPointLength  << '\n';
	of << "pointLength\t" <<   pointLength  << '\n';
	of << "wallThickness\t" <<   wallThickness << '\n';
	of << "timeStep\t" <<   timeStep  << '\n';
	of << "stopTime\t" <<   stopTime  << '\n';
  of << "measureTime\t" <<   measureTime  << '\n';
  of << "measureCellPars\t" <<   measureCellPars  << '\n';
  of << "diffusionType\t" <<   DiffusionTypeText[diffusionType]  << '\n';
  of << "useSkipList\t" <<   useSkipList   << '\n';
  of << "D\t" <<   D   << '\n';
  of << "Dwall\t" <<   Dwall   << '\n';
  //of << "decayRateCell\t" <<   decayRateCell  << '\n';
  of << "decayRateWall\t" <<   decayRateWall  << '\n';
  for (int i=FIRST_CELL_ID; i< nCellTypes +1 ; i++){
    of << "cell\t" << i << '\t' << Pin[i] << '\t' << PoutNorth[i] << '\t' << PoutEast[i] << '\t' << PoutSouth[i] << '\t' << PoutWest[i] << '\t' << Production[i] << '\t' << decayRateCell[i] << '\t' << QNorth[i] << '\t' << QEast[i] << '\t' << QSouth[i] << '\t' << QWest[i] << '\n';
  }
  of.close();
	of.open(string(outputDir + "/cellPars.txt").c_str());
  writeCellParsDescriptors(of); 
  for (int i=FIRST_CELL_ID; i< nCellIDs+1 ; i++){
    of << i << '\t' << cellPars[i] ;
  }
  of.close();
  return true;
}

bool Parameters::writeCellPars(int t) {
	ofstream  of;
	of.open(string(outputDir + "/cellPars_t" + to_str(t) +".txt").c_str());
  writeCellParsDescriptors(of); 
  for (int i=FIRST_CELL_ID; i< nCellIDs+1 ; i++){
    of << i << '\t' << cellPars[i] ;
  }
  of.close();
  return true;
}

/****************** class CellPars ********************/

CellPars::CellPars(int t, Parameters & p) : type(t), nX(0),nY(0),conc(0.) {
  Pin=p.Pin[t];
  Production=p.Production[t];
  decay=p.decayRateCell[t];
  return;
}

CellPars::CellPars(int t, double p, double d, double pin, double PN, double PE, double PS, double PW ) : type(t), Production(p), decay(d), Pin(pin) {
  Pout[0]=PN; Pout[1]=PE; Pout[2]=PS; Pout[3]=PW; 
  nX=0;
  nY=0;
  conc=0.;
  return;
}

CellPars::~CellPars(void) {
  return;
}

void writeCellParsDescriptors(ostream& o) {
  o << "# ID\ttype\tProduction\tdecay\tPin\tPout(N)\tPout(E)\tPout(S)\tPout(W)\t#neigh\tq(pairs: id,value)\n";
  return;
}


template <class key, class T> ostream & operator<<(ostream& o, const map<key,T> m) {
  for (  typename map<key,T>::const_iterator it=m.begin(); it != m.end(); it++ ) {
    o << (*it).first << '\t' << (*it).second << '\t';
  }
  return o; 
}

ostream& operator<<(ostream& o, const CellPars cp) {
// # decimalen: <<setprecision(9) 
  return o << cp.type << '\t' << cp.Production << '\t' << cp.decay << '\t' << cp.Pin << '\t' \
<< cp.Pout[0] << '\t'<< cp.Pout[1] << '\t'<< cp.Pout[2] << '\t'<< cp.Pout[3] << '\t' \
//<< cp.q.size() << '\t' << cp.q << '\n';
<< cp.q.size() << '\t' << cp.q << '\t' << cp.nX <<'\t' << cp.nY << '\t' << cp.conc << '\n';
}

bool CellPars::fixNeighPars(Parameters & p, int ** idNumbers, int xpos, int ypos) {
  // assumptions: xpos,ypos = top left corner; cells are rectangular;
  // This function includes the result of CellPars::fixSize, so no need to call that one if this one is called.
  int neigh = 0, right = 0,bottom = 0; // corners
  int k, myID,yourID;
  myID = idNumbers[xpos][ypos];
  // Pout (by direction)
  Pout[0]=p.PoutNorth[p.cellPars[myID].type];
  Pout[1]=p.PoutEast[p.cellPars[myID].type];
  Pout[2]=p.PoutSouth[p.cellPars[myID].type];
  Pout[3]=p.PoutWest[p.cellPars[myID].type];
  // north
  if (ypos > 1) {
    k =0;
    while (xpos + k < p.xSize){
      if (idNumbers[xpos+k][ypos] == myID) {
        yourID = idNumbers[xpos+k][ypos-2];
        if (yourID >= FIRST_CELL_ID) {
          if ( yourID != neigh) {
            neigh = yourID;
            q[neigh] = 0.5*(p.QNorth[p.cellPars[myID].type]+p.QSouth[p.cellPars[neigh].type]); // default: average of two options.
            //Pout[neigh] = p.PoutNorth[myID]; // default: own value.
          }
        }
      }
      else {
        right=xpos+k-1;
        break;
      }
      k++;
    }
    nX = k; 
  }
  else {
    k =0;
    while (xpos + k < p.xSize){
      if (idNumbers[xpos+k][ypos] == myID) {
        k++;
      }
      else {
        right=xpos+k-1;
        break;
      }
    }
    nX = k; 
  }
  // west
  if ( xpos > 1 ) {
    k=0;
    while (ypos + k < p.ySize){
      if (idNumbers[xpos][ypos+k] == myID) {
        yourID = idNumbers[xpos-2][ypos+k];
        if (yourID >= FIRST_CELL_ID) {
          if ( yourID != neigh) {
            neigh = yourID;
            q[neigh] = 0.5*(p.QWest[p.cellPars[myID].type]+p.QEast[p.cellPars[neigh].type]); // default: average of two options.
            //Pout[neigh] = p.PoutWest[myID]; // default: own value.
          }
        }
      }
      else {
        bottom=ypos+k-1;
        break;
      }
      k++;
    }
    nY = k; 
  }
  else {
    k=0;
    while (ypos + k < p.ySize){
      if (idNumbers[xpos][ypos+k] == myID) {
        k++;
      }
      else {
        bottom=ypos+k-1;
        break;
      }
    }
    nY = k; 
  }
  // east
  if (right && right +2 < p.xSize ) {
    k=0;
    while (ypos + k < p.ySize){
      if (idNumbers[right][ypos+k] == myID) {
        yourID = idNumbers[right+2][ypos+k];
        if (yourID >= FIRST_CELL_ID) {
          if ( yourID != neigh) {
            neigh = yourID;
            q[neigh] = 0.5*(p.QEast[p.cellPars[myID].type]+p.QWest[p.cellPars[neigh].type]); // default: average of two options.
            //Pout[neigh] = p.PoutEast[myID]; // default: own value.
          }
        }
      }
      else {
        bottom=ypos+k-1;
        break;
      }
      k++;
    }
  }
  // south
  if (bottom && bottom + 2 < p.ySize) {
    k =0;
    while (xpos + k < p.xSize){
      if (idNumbers[xpos+k][bottom] == myID) {
        yourID = idNumbers[xpos+k][bottom+2];
        if (yourID >= FIRST_CELL_ID) {
          if ( yourID != neigh) {
            neigh = yourID;
            q[neigh] = 0.5*(p.QSouth[p.cellPars[myID].type]+p.QNorth[p.cellPars[neigh].type]); // default: average of two options.
            //Pout[neigh] = p.PoutSouth[myID]; // default: own value.
          }
        }
      }
      else {
        break;
      }
      k++;
    }
  }
  return true;
}

bool CellPars::fixSize(Parameters & p, int ** idNumbers, int xpos, int ypos) {
  // assumptions: xpos,ypos = top left corner; cells are rectangular;
  int k, myID;
  myID = idNumbers[xpos][ypos];
  // north
  k =0;
  while (xpos + k < p.xSize){
    if (idNumbers[xpos+k][ypos] == myID) {
      k++;
    }
    else {
      break;
    }
  }
  nX = k; 
  k=0;
  while (ypos + k < p.ySize){
    if (idNumbers[xpos][ypos+k] == myID) {
      k++;
    }
    else {
      break;
    }
  }
  nY = k; 
  return true;
}
