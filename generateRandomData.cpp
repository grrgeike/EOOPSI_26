#include <iostream>
#include <fstream>
#include <string>
#include <random>
#include <unordered_set>
#include <bitset>
#include <cmath>
#include <filesystem>

using namespace std;

// 将随机 64-bit 转成 hex 字符串
string to_hex(uint64_t x) {
    const char *hex_chars = "0123456789ABCDEF";
    string s(16, '0');
    for (int i = 15; i >= 0; --i) {
        s[i] = hex_chars[x & 0xF];
        x >>= 4;
    }
    return s;
}

// 生成长度为 k 位的随机二进制字符串（以 hex 表示）
string random_kbit_hex(mt19937_64 &gen, int kappa) {
    int n64 = (kappa + 63) / 64;
    string s;
    for (int i = 0; i < n64; ++i) {
        uint64_t r = gen();
        s += to_hex(r);
    }
    // 截断到 κ 位（近似：hex * 4 bit）
    int hex_len = (kappa + 3) / 4;
    return s.substr(0, hex_len);
}

int main(int argc, char* argv[]) {
    // ========== 参数设置 ==========
    int N = 2097152;             // 每方元素数量
    double alpha = 0.1;        // 交集比例
    int kappa = 128;           // 每个元素比特长度
    string dir = "EOOPSI_data";       // 输出目录
    string fileA = dir + "/2^21_0.1_Alice.txt";
    string fileB = dir + "/2^21_0.1_Bob.txt";

    if (argc >= 2) N = stoi(argv[1]);
    if (argc >= 3) alpha = stod(argv[2]);
    if (argc >= 4) kappa = stoi(argv[3]);

    cout << "Generating datasets..." << endl;
    cout << "  Elements per set: " << N << endl;
    cout << "  Intersection ratio: " << alpha << endl;
    cout << "  Data length (bits): " << kappa << endl;

    filesystem::create_directories(dir);

    int n_inter = round(alpha * N);
    int n_unique = N - n_inter;

    mt19937_64 gen(random_device{}());
    unordered_set<string> intersection, Aset, Bset;

    // 1️⃣ 生成交集部分
    while ((int)intersection.size() < n_inter) {
        intersection.insert(random_kbit_hex(gen, kappa));
    }

    // 2️⃣ Alice = intersection ∪ A_extra
    Aset = intersection;
    while ((int)Aset.size() < N) {
        Aset.insert(random_kbit_hex(gen, kappa));
    }

    // 3️⃣ Bob = intersection ∪ B_extra
    Bset = intersection;
    while ((int)Bset.size() < N) {
        Bset.insert(random_kbit_hex(gen, kappa));
    }

    // 4️⃣ 写文件
    ofstream fa(fileA), fb(fileB);
    for (auto &x : Aset) fa << x << "\n";
    for (auto &x : Bset) fb << x << "\n";
    fa.close(); fb.close();

    cout << "Done.\n";
    cout << "  Alice file: " << fileA << " (" << Aset.size() << " items)\n";
    cout << "  Bob file:   " << fileB << " (" << Bset.size() << " items)\n";
    cout << "  True intersection: " << intersection.size() << " elements\n";
    return 0;
}
