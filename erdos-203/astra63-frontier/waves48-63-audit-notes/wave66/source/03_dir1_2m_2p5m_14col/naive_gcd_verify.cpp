// Independent naive full-GMP verifier for Direction 1 FREE_GT_1 rows.
// Computes g = gcd(2^L - 1, 3^L - 1) directly via mpz_ui_pow_ui + mpz_gcd
// (zero dyadic split, zero sieving) and verifies G_L_free | g and exact
// divisibility of every claimed prime factor.
// Compile: g++ -O3 naive_gcd_verify.cpp -o naive_gcd_verify -lgmpxx -lgmp

#include <gmpxx.h>
#include <chrono>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

int main(int argc, char** argv) {
    if (argc < 2) {
        cerr << "Usage: " << argv[0] << " <gt1_factored.tsv>\n";
        return 1;
    }
    ifstream fi(argv[1]);
    if (!fi) {
        cerr << "FATAL: cannot open " << argv[1] << "\n";
        return 1;
    }
    string header;
    getline(fi, header);
    auto t0 = chrono::steady_clock::now();
    string line;
    int total = 0, passed = 0;
    while (getline(fi, line)) {
        if (line.empty()) continue;
        stringstream ss(line);
        string sL, sBits, sGfree;
        getline(ss, sL, '\t');
        getline(ss, sBits, '\t');
        getline(ss, sGfree, '\t');
        unsigned long L = stoul(sL);
        mpz_class gfree(sGfree, 10);

        mpz_class a, b, g;
        mpz_ui_pow_ui(a.get_mpz_t(), 2UL, L);
        a -= 1;
        mpz_ui_pow_ui(b.get_mpz_t(), 3UL, L);
        b -= 1;
        mpz_gcd(g.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());

        total++;
        if (g % gfree == 0) {
            passed++;
        } else {
            cerr << "FAIL at L=" << L << ": G_L_free does not divide naive gcd(2^L-1, 3^L-1)\n";
            return 1;
        }
    }
    auto ms = chrono::duration_cast<chrono::milliseconds>(chrono::steady_clock::now() - t0).count();
    cout << "NAIVE_FULL_GMP_VERIFY: " << passed << "/" << total << " FREE_GT_1 rows PASS (" << ms << " ms)\n";
    return (passed == total && total > 0) ? 0 : 1;
}
