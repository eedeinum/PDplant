#include <cmath>
#include <string>
#include <cstring>
#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <stdexcept>
#include <stdlib.h>
#include <map>
#include <sys/stat.h>


using namespace std;

#define ZERO_CUTOFF 1E-90
#define ZERO_CUTOFF_PARS 1E-16
#define DUMMY_VALUE 1234567.
#define FIRST_CELL_ID 10

#define BOOKKEEPING_CONC

//#define DBG_CHECK_ALL
//#define DBG_SHOW_MATRIX

int main(int argc, char* argv[]);

typedef enum { b_northWallSouthInflux, b_northWallSouthWall, b_COUNT_LAST } BoundaryType;
extern string BoundaryTypeText[]; //= {"northWallSouthInflux", "northWallSouthWall"};
typedef enum { d_FTCS, d_ADI, d_ADIpenta, d_COUNT_LAST } DiffusionType;
extern string DiffusionTypeText[]; // = {"FTCS", "ADI", "ADIpenta"};
typedef enum { in_type, in_id, in_COUNT_LAST } InputType;
extern string InputTypeText[]; // {"type", "in"}
typedef enum { dir_x, dir_y, dir_COUNT_LAST } Direction;
typedef enum { wind_north, wind_east, wind_south, wind_west, wind_COUNT_LAST } WindDirection;

class CellPars;
class Parameters;

class TridiagonalEquation {
public:
	int n;
	double **A;
	double *b;
  int *skipList;
	bool solve();
  bool solve( double **, int, Direction);
  bool solve( double **, int, Direction, int);
  bool solveUpdateConc(double ** , int , Direction, int ** , Parameters & , int );
	TridiagonalEquation(void) : n(0), A(NULL), b(NULL), skipList(NULL) {};
	TridiagonalEquation(int m, bool, bool); 
	~TridiagonalEquation();
};

class PentadiagonalEquation {
public:
	int n;
	double **A;
	double *b;
	bool solve();
  //bool solve( double **, int, Direction);
  bool solve( double **, int, Direction, int);
  bool solveUpdateConc(double ** b, int id_xy, Direction dir, int ** id, Parameters & p, int );
  //bool solve2( double **, int, Direction, int);
	PentadiagonalEquation(void) : n(0), A(NULL), b(NULL) {};
	PentadiagonalEquation(int m, bool); 
	~PentadiagonalEquation();
};

class Parameters {
  public:
  int nCellTypes;
  int nCellIDs;
  int xSize;
  int ySize;
  double wallThickness; // microns
  double timeStep; //seconds
  double stopTime; //seconds
  double measureTime; //seconds
  bool measureCellPars;
	DiffusionType diffusionType;
	InputType inputType;
  vector <CellPars> cellPars;
  vector <double> Pin;
  vector <double> PoutNorth;
  vector <double> PoutEast;
  vector <double> PoutSouth;
  vector <double> PoutWest;
  vector <double> QNorth;
  vector <double> QEast;
  vector <double> QSouth;
  vector <double> QWest;
  vector <double> Production;
  double D;    // micron ^2 / second
  double Dwall;    // micron ^2 / second
  vector <double> decayRateCell; // /second
  double decayRateWall; // /second
  bool readFromFile(char * fileName, bool firstrun = true);
  void loadParamCellPars(bool & recognized, ifstream & file, string & id, const char * tag, int & nCurrent);
  bool check(void);
  bool process(void);
  bool writeToFile(void);
  bool writeCellPars(int);
  bool useSkipList;
  double invWallThickness;
  double pointLength;
  double invPointLength;
  double invSquarePointLength; 
  string outputDir;
  string typeFileName;
  string idFileName;
  string initConcFileName;
  string cellParFile;
  Parameters(void);
  ~Parameters(void);
};

class CellPars {
  public:
  /* bookkeeping; */
  // double xPixel;
  // double yPixel;
  int nX, nY; // size: number of pixels
  double conc; // should be per substance!
  /* pars */
  int type;
  //NeighPars q;
  //NeighPars Pout;
  map <int,double> q;// should be per substance!
  //map <int,double> Pout;// should be per substance!
  double Pout[4]; // NESW
  double Production;// should be per substance!
  double Pin;// should be per substance!
  double decay;// should be per substance!
  /* functions */
  CellPars(void) : type(0), Production(0.), Pin(0.), decay (0.), nX(0), nY(0), conc(0.) {};
  CellPars(int,Parameters & p);
  CellPars(int,double,double,double,double,double,double,double);
  ~CellPars(void);
  bool fixNeighPars(Parameters & p, int **, int xpos, int ypos);
  bool fixSize(Parameters & p, int **, int xpos, int ypos);
};

ostream& operator<<(ostream&, const CellPars);
//ostream& operator<<(ostream& o, const map<key,T> m);
void writeCellParsDescriptors(ostream&);



class PDEconstants {
public:
	double sWall; //(1-1)
	double sCell; //(X-X)
	double sWall2Cross; // 1->2
	double sCross2Wall; // 2->1
	double sWall2WedgeSide ; // 1->3 (from east and west), etc
	double sWall2WedgeMid ; // 1->3 (from north), etc
	double sWedgeSide2Wall ; // 3->1 (to east and west), etc
	double sWedgeMid2Wall ; // 3->1 (to north), etc
	double sWedge2Wedge ; // 3-5 and 4-6
	double sTr2Cell; // 1-6 -> X
	double sTrCellCell; // X <-> X via 7
	double sTr2Wall; // X->1
	double sTr2Wedge; // X -> 3-6
	double decayWall; // (for ADI only)
  double decayCell(double decay); //ADI: new method
  double decayTransport(double decay); //ADI: new method
  //double decayProduction(double decay); //ADI: new method
  double decayProduction; // = methodAlpha. No longer a function
	//double * decayCell; // (for ADI only)
	//double * decayTransport; // (for ADI only)
	//double * decayProduction; // for production (linear w time): only half of total production available for decay; more different from "decayFull" than name suggests!!
	//PDEconstants(void) : sWall(1.), sCell(1.), sWall2Cross(1.), sCross2Wall(1.), sWall2WedgeSide (1.), sWall2WedgeMid (1.), sWedgeSide2Wall (1.), sWedgeMid2Wall (1.), sTr2Cell(1.), sTr2Wall(1.), sTr2Wedge(1.) {};
	PDEconstants(Parameters &);
  ~PDEconstants();
private:
  double methodAlpha;
  double decayWallParameter;
};

class Grid {
public:
  int xSize;
  int ySize;
  bool ownerOfID;
  double ** conc;
  int ** id; // id: 0 = nothing ("medium"), 1 = wall, 2 = cell.
  Grid(void) : xSize(0), ySize(0), ownerOfID(false), conc(NULL), id(NULL) {};
  Grid(int, int, bool, int**);
  ~Grid();
  bool decay(Parameters & p);
  bool produce(Parameters & p);
  bool diffuse(Parameters & p, Grid & gridNew, PDEconstants & pde, TridiagonalEquation &, TridiagonalEquation &, PentadiagonalEquation &, PentadiagonalEquation & );
  bool diffuseADI(Parameters & p, Grid & gridNew, PDEconstants & pde, TridiagonalEquation &, TridiagonalEquation &);
  bool diffuseFTCS(Parameters & p, Grid & gridNew, PDEconstants & pde );
  bool diffuseProduceDecayADI(Parameters & p, Grid & gridNew, PDEconstants & pde, TridiagonalEquation &, TridiagonalEquation & );
  bool diffuseProduceDecayADIpenta(Parameters & p, Grid & gridNew, PDEconstants & pde, PentadiagonalEquation &, PentadiagonalEquation & );
  pair<double,double> findRateComplete(int i, int j, Direction dir, Parameters & p, PDEconstants & pde ); // rates include multiplication by respective concentrations.
  bool readFromFile(Parameters & p);
  bool fixTypeID(Parameters & p);
  bool writeToFileID(Parameters & p);
  bool writeToFileType(Parameters & p);
  bool writeToFileConc(Parameters & p);
  bool writeToFileConc(ofstream &);
  bool writeToFileConc(ofstream &, double);
};

class System {
public:
  Grid * gridA;
  Grid * gridB;
  Grid * gridNew;
  Grid * gridOld;
  TridiagonalEquation * triX;
  TridiagonalEquation * triY;
  PentadiagonalEquation * pentaX;
  PentadiagonalEquation * pentaY;
  bool init(void);
  int run(void);
  bool initializeOutput(void);
  ofstream measurementFile;
private:
  int phase;  // 0: A = old, B = new; 1: A = new, B = old
  Parameters  pars;
  PDEconstants * pde;
  int intStopTime;
  int intMeasureTime;
  double time; //seconds
	int stabilityCheck(void);
public:
  System(void);
  System(char *);
  ~System(void);
};

//double sqr(double d) {return d*d;};

template <class T> inline string to_str (const T& t)
{
  stringstream ss;
  ss << t;
  return ss.str();
}
