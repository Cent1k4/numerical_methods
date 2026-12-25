#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <algorithm>
#include "solver.h"

using namespace std;

int main() {
    initAnalytical();

    double targetEps = 0.5e-6;
    int n = 10;
    double eps1 = 1.0, maxX = 0.0;
    vector<double> v;

    while (n <= 1000000) {
        v = solveNumeric(n);
        eps1 = calcError(n, v, maxX);
        if (eps1 <= targetEps) break;
        n *= 2;
    }

    cout << "n = " << n
        << "; eps = " << scientific << setprecision(6) << targetEps
        << "; eps1 = " << eps1
        << "; x = " << fixed << setprecision(6) << maxX << "\n\n";

    ofstream fRep("spravka.txt");
    fRep << "Для решения задачи использована равномерная сетка с числом разбиений n = " << n
        << "; задача должна быть решена с погрешностью не более eps = " << scientific << setprecision(6) << targetEps
        << "; задача решена с погрешностью eps1 = " << eps1
        << "; максимальное отклонение аналитического и численного решений наблюдается в точке x = "
        << fixed << setprecision(6) << maxX << "\n";
    fRep.close();

    ofstream fTab2("table2.csv");
    fTab2 << "i,x_i,u_i,v_i,diff\n";
    int step = max(1, n / 200);
    double h = 1.0 / n;
    for (int i = 0; i <= n; i += step) {
        double x = i * h;
        double u = uExact(x);
        fTab2 << i << "," << fixed << setprecision(8) << x << ","
            << setprecision(10) << u << "," << v[i] << ","
            << scientific << setprecision(6) << (u - v[i]) << "\n";
    }
    if (n % step != 0) {
        double u = uExact(1.0);
        fTab2 << n << "," << fixed << setprecision(8) << 1.0 << ","
            << setprecision(10) << u << "," << v[n] << ","
            << scientific << setprecision(6) << (u - v[n]) << "\n";
    }
    fTab2.close();


    ofstream fTab4("table4.csv");
    fTab4 << "n,eps1,ratio,order\n";
    cout << "n\teps1\t\tratio\torder\n";
    int testN[] = { 10, 20, 40, 80, 160 };
    double prevErr = 0.0;
    for (int k = 0; k < 5; k++) {
        int curN = testN[k];
        vector<double> curV = solveNumeric(curN);
        double tmpX;
        double curErr = calcError(curN, curV, tmpX);

        cout << curN << "\t" << scientific << setprecision(6) << curErr;
        fTab4 << curN << "," << scientific << setprecision(8) << curErr << ",";
        if (k > 0) {
            double ratio = prevErr / curErr;
            double order = log2(ratio);
            cout << "\t" << fixed << setprecision(3) << ratio << "\t" << order;
            fTab4 << fixed << setprecision(4) << ratio << "," << order;
        }
        else {
            fTab4 << ",";
        }
        cout << "\n";
        fTab4 << "\n";
        prevErr = curErr;
    }
    fTab4.close();

    ofstream fTab6("table6.csv");
    fTab6 << "n,eps1,lg_n,minus_lg_eps1\n";
    cout << "\nn\teps1\t\tlg(n)\t-lg(eps1)\n";
    int wideN[] = { 10, 20, 50, 80, 100, 200, 500, 800, 1000, 10000, 100000, 1000000 };
    for (int curN : wideN) {
        vector<double> curV = solveNumeric(curN);
        double tmpX;
        double curErr = calcError(curN, curV, tmpX);
        double lgN = log10((double)curN);
        double mLgEps = (curErr > 0.0) ? -log10(curErr) : 0.0;

        cout << curN << "\t" << scientific << setprecision(6) << curErr
            << "\t" << fixed << setprecision(3) << lgN << "\t" << mLgEps << "\n";
        fTab6 << curN << "," << scientific << setprecision(8) << curErr << ","
            << fixed << setprecision(4) << lgN << "," << mLgEps << "\n";
    }
    fTab6.close();

    return 0;
}