#include <bits/stdc++.h>
using namespace std;
using int64 = long long;

// ---------- CONFIG ----------
const long long MOD = 1000000007; // large prime for modulo arithmetic

// ---------- Utility: convert base-b string -> decimal mod MOD ----------
int digitVal(char c) {
    if (isdigit(c)) return c - '0';
    return 10 + (tolower(c) - 'a');
}

long long toDecimalMod(const string &s, int base) {
    long long num = 0;
    for (char c : s) {
        int val = digitVal(c);
        num = (num * base + val) % MOD;
    }
    return num;
}

// ---------- Modular helpers ----------
long long modPow(long long a, long long e, long long mod=MOD) {
    long long r = 1;
    while (e) {
        if (e & 1) r = (__int128)r * a % mod;
        a = (__int128)a * a % mod;
        e >>= 1;
    }
    return r;
}

long long modInv(long long a, long long mod=MOD) {
    return modPow(a, mod - 2, mod);
}

// ---------- Lagrange interpolation to find f(0) ----------
long long lagrangeAtZero(const vector<pair<long long,long long>>& points, int k) {
    long long secret = 0;
    for (int i = 0; i < k; i++) {
        long long xi = points[i].first;
        long long yi = points[i].second;

        long long num = 1, den = 1;
        for (int j = 0; j < k; j++) {
            if (i == j) continue;
            long long xj = points[j].first;
            num = (num * (-xj + MOD)) % MOD;
            den = (den * (xi - xj + MOD)) % MOD;
        }
        long long li = num * modInv(den) % MOD;
        secret = (secret + yi * li) % MOD;
    }
    return (secret + MOD) % MOD;
}

// ---------- Polynomial evaluation at x ----------
long long evalPolyAtX(const vector<pair<long long,long long>>& points, int k, long long x) {
    long long res = 0;
    for (int i = 0; i < k; i++) {
        long long xi = points[i].first;
        long long yi = points[i].second;

        long long num = 1, den = 1;
        for (int j = 0; j < k; j++) {
            if (i == j) continue;
            long long xj = points[j].first;
            num = (num * (x - xj + MOD)) % MOD;
            den = (den * (xi - xj + MOD)) % MOD;
        }
        long long li = num * modInv(den) % MOD;
        res = (res + yi * li) % MOD;
    }
    return (res + MOD) % MOD;
}

int main() {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);

    int n = 10, k = 7;
    vector<pair<long long,long long>> shares;

    // input shares (x, value mod MOD)
    shares.push_back({1,  toDecimalMod("13444211440455345511", 6)});
    shares.push_back({2,  toDecimalMod("aed7015a346d635", 15)});
    shares.push_back({3,  toDecimalMod("6aeeb69631c227c", 15)});
    shares.push_back({4,  toDecimalMod("e1b5e05623d881f", 16)});
    shares.push_back({5,  toDecimalMod("316034514573652620673", 8)});
    shares.push_back({6,  toDecimalMod("2122212201122002221120200210011020220200", 3)});
    shares.push_back({7,  toDecimalMod("20120221122211000100210021102001201112121", 3)});
    shares.push_back({8,  toDecimalMod("20220554335330240002224253", 6)});
    shares.push_back({9,  toDecimalMod("45153788322a1255483", 12)});
    shares.push_back({10, toDecimalMod("1101613130313526312514143", 7)});

    // pick first k shares to reconstruct
    vector<pair<long long,long long>> subset(shares.begin(), shares.begin() + k);

    // recover secret f(0)
    long long secret = lagrangeAtZero(subset, k);
    cout << "Recovered Secret (mod " << MOD << "): " << secret << "\n";

    // validate all shares
    cout << "Checking all shares...\n";
    for (auto [x,y] : shares) {
        long long expected = evalPolyAtX(subset, k, x);
        if (expected != y) {
            cout << "Wrong share: x=" << x << ", provided=" << y 
                 << ", expected=" << expected << "\n";
        }
    }

    return 0;
}