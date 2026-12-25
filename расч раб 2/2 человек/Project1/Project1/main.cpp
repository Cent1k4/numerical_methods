#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include "solver.h"

using namespace std;

int main() {
    double targetEps = 0.5e-6;
    int n = 10;
    double eps2 = 1.0, maxX = 0.0;
    vector<double> v, v2;

    int maxN = 524288;
    while (true) {
        v = solveNumeric(n);
        v2 = solveNumeric(2 * n);
        eps2 = calcEps2(n, v, v2, maxX);
        if (eps2 <= targetEps || n * 2 > maxN) break;
        n *= 2;
    }

    cout << "n = " << n
        << "; eps = " << scientific << setprecision(6) << targetEps
        << "; eps2 = " << eps2
        << "; x = " << fixed << setprecision(6) << maxX << "\n\n";

    ofstream fRep("spravka.txt");
    fRep << "Для решения задачи использована равномерная сетка с числом разбиений n = " << n
        << "; задача должна быть решена с заданной точностью eps = " << scientific << setprecision(6) << targetEps
        << "; задача решена с точностью eps2 = " << eps2
        << "; максимальная разность численных решений в общих узлах сетки наблюдается в точке x = "
        << fixed << setprecision(6) << maxX << "\n";
    fRep.close();

    ofstream fTab3("table3.csv");
    fTab3 << "i,x_i,v_i,v2_2i,diff\n";
    int step = max(1, n / 200);
    double h = 1.0 / n;
    for (int i = 0; i <= n; i += step) {
        double x = i * h;
        fTab3 << i << "," << fixed << setprecision(8) << x << ","
            << setprecision(10) << v[i] << "," << v2[2 * i] << ","
            << scientific << setprecision(6) << (v[i] - v2[2 * i]) << "\n";
    }
    if (n % step != 0) {
        fTab3 << n << "," << fixed << setprecision(8) << 1.0 << ","
            << setprecision(10) << v[n] << "," << v2[2 * n] << ","
            << scientific << setprecision(6) << (v[n] - v2[2 * n]) << "\n";
    }
    fTab3.close();

    ofstream fTab5("table5.csv");
    fTab5 << "n,eps2,ratio,order\n";
    cout << "n\teps2\t\tratio\torder\n";
    int testN[] = { 10, 20, 40, 80, 160 };
    double prevEps = 0.0;
    for (int k = 0; k < 5; k++) {
        int curN = testN[k];
        vector<double> curV = solveNumeric(curN);
        vector<double> curV2 = solveNumeric(2 * curN);
        double tmpX;
        double curEps = calcEps2(curN, curV, curV2, tmpX);

        cout << curN << "\t" << scientific << setprecision(6) << curEps;
        fTab5 << curN << "," << scientific << setprecision(8) << curEps << ",";
        if (k > 0) {
            double ratio = prevEps / curEps;
            double order = log2(ratio);
            cout << "\t" << fixed << setprecision(3) << ratio << "\t" << order;
            fTab5 << fixed << setprecision(4) << ratio << "," << order;
        }
        else {
            fTab5 << ",";
        }
        cout << "\n";
        fTab5 << "\n";
        prevEps = curEps;
    }
    fTab5.close();

    ofstream fTab6("table6.csv");
    fTab6 << "n,eps2,lg_n,minus_lg_eps2\n";
    cout << "\nn\teps2\t\tlg(n)\t-lg(eps2)\n";
    int wideN[] = { 10, 20, 50, 80, 100, 200, 500, 800, 1000, 10000, 100000, 1000000 };
    for (int curN : wideN) {
        vector<double> curV = solveNumeric(curN);
        vector<double> curV2 = solveNumeric(2 * curN);
        double tmpX;
        double curEps = calcEps2(curN, curV, curV2, tmpX);
        double lgN = log10((double)curN);
        double mLgEps = (curEps > 0.0) ? -log10(curEps) : 0.0;

        cout << curN << "\t" << scientific << setprecision(6) << curEps
            << "\t" << fixed << setprecision(3) << lgN << "\t" << mLgEps << "\n";
        fTab6 << curN << "," << scientific << setprecision(8) << curEps << ","
            << fixed << setprecision(4) << lgN << "," << mLgEps << "\n";
    }
    fTab6.close();

    return 0;
}