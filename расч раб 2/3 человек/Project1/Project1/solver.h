#pragma once
#include <vector>

void initAnalytical();
double uExact(double x);
std::vector<double> solveNumeric(int n);
double calcError(int n, const std::vector<double>& v, double& maxX);