#pragma once
#include <vector>

std::vector<double> solveNumeric(int n);
double calcEps2(int n, const std::vector<double>& v, const std::vector<double>& v2, double& maxX);