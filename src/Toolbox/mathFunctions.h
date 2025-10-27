//#include <stdlib.h>
#include <cmath>
#include <algorithm>  // std::partial_sort
#include <numeric>
#include <ctime>
#include <Eigen\Dense>
#include "dprint.h"
#define PI 3.14159265358979323
double conservativeArcCos(double dot);

class randomNumberGen
{
public:
	randomNumberGen() {
		srand((unsigned)time(NULL));
	};
	~randomNumberGen() {};
public:
	double get() { return rand() * 1.0 / RAND_MAX; }
};

double ICP_Energy(Eigen::Matrix3Xd &X, Eigen::Matrix3Xd &Y);

void findTopIndices(const std::vector<double>& vec, std::vector<int> &topId, int topNum, bool max);
