#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <cmath>
#include <unordered_map>
#include <chrono>
#include <random>
#include <cstdint>
#include <set>
#include "ObliviousDictionary.h"

#define ALICE_FILENAME "../EOOPSI_data/2^20_0.2_Alice.txt"
#define BOB_FILENAME   "../EOOPSI_data/2^20_0.2_Bob.txt"
#define NUMELEMENTS    1048576

using namespace std;
using namespace std::chrono;

// 两个哈希函数
size_t hash1(const string& data) {
    return hash<string>{}(data);
}
size_t hash2(const string& data) {
    size_t h = 5381;
    for (char c : data) h = ((h << 5) + h) + c;
    return h;
}

// XOR-OPSI 的 compute_v
vector<uint64_t> compute_v(const vector<uint64_t>& a,
                           const vector<uint64_t>& D,
                           const vector<uint64_t>& s,
                           const vector<pair<int,int>>& index,
                           int size, int k) {
    uint64_t aa = a.back();
    vector<uint64_t> result(size);
    #pragma omp parallel for
    for (int i = 0; i < size; ++i) {
        if (k == 0)
            result[i] = aa ^ (D[i] & s[index[i].first]);
        else
            result[i] = aa ^ (D[i] & s[index[i].second]);
    }
    return result;
}

int main() {
    // 1. 读取 Alice/Bob 原始数据到内存
    vector<string> aliceLines; aliceLines.reserve(NUMELEMENTS);
    vector<string> bobLines;   bobLines.reserve(NUMELEMENTS);
    string line;
    int cnt = 0;
    ifstream fA(ALICE_FILENAME);
    if (!fA.is_open()) { cerr << "无法打开 Alice 文件!" << endl; return 1; }
    while (getline(fA, line) && cnt < NUMELEMENTS) { aliceLines.push_back(line); ++cnt; }
    fA.close();

    cnt = 0;
    ifstream fB(BOB_FILENAME);
    if (!fB.is_open()) { cerr << "无法打开 Bob 文件!" << endl; return 1; }
    while (getline(fB, line) && cnt < NUMELEMENTS) { bobLines.push_back(line); ++cnt; }
    fB.close();

    // 2. 计算 Bloom filter 大小
    int numElements = NUMELEMENTS;

    double p = 0.0001;
    int optimalFilterSize = -(numElements * log(p)) / pow(log(2), 2);
    cout << "使用布隆过滤器大小: " << optimalFilterSize << " 位" << endl;

    // 3. 对每个元素计算两个哈希位置
    vector<pair<size_t,size_t>> idxA, idxB;
    auto t0_0 = high_resolution_clock::now();
    idxA.reserve(aliceLines.size()); idxB.reserve(bobLines.size());
    #pragma omp parallel for
    for (auto& s : aliceLines) {
        size_t h1 = hash1(s) % optimalFilterSize;
        size_t h2 = hash2(s) % optimalFilterSize;
        #pragma omp critical
        idxA.emplace_back(h1, h2);
    }
    auto t0_1 = high_resolution_clock::now();
    #pragma omp parallel for
    for (auto& s : bobLines) {
        size_t h1 = hash1(s) % optimalFilterSize;
        size_t h2 = hash2(s) % optimalFilterSize;
        idxB.emplace_back(h1, h2);
    }
    auto t0_2 = high_resolution_clock::now();

    size_t totalSize = idxA.size()*sizeof(pair<int,int>);
    double Commu_1 = static_cast<double>(totalSize) / (1024*1024);

    cout<<"Alice: "<<idxA.size()<<"个位置元组         " <<"用时: "
        <<duration_cast<milliseconds>(t0_1 - t0_0).count()
        <<"ms"<<endl; 
    cout<<"Bob:   "<<idxB.size()<<"个位置元组         " <<"用时: "
        <<duration_cast<milliseconds>(t0_1 - t0_0).count()
        <<"ms"<<endl; 
    cout<<"总通信量为: "<< fixed << 2*Commu_1 <<" MB"<<endl;
    cout<<"------------------------Alice和Bob将位置元组发送给Server端-------------------------"<<endl;

    // 4. 构建 Bob 的 Bloom filter
    vector<bool> bloomB(optimalFilterSize, false);
    #pragma omp parallel for
    for (auto& p : idxB) {
        bloomB[p.first] = true;
        bloomB[p.second] = true;
    }

    // 5. 初筛 Alice
    vector<int> interA;
    auto t1 = high_resolution_clock::now();
    #pragma omp parallel for
    for (int i = 0; i < (int)idxA.size(); ++i) {
        auto [f1, f2] = idxA[i];
        if (bloomB[f1] && bloomB[f2]) interA.push_back(i);
    }
    auto t2 = high_resolution_clock::now();
    cout << "服务器初筛时间为: "
         << duration_cast<milliseconds>(t2 - t1).count() << " ms" << endl;
    cout << "疑似交集(Alice): " << interA.size() << " 个元素" << endl;

    // 6. 构建 Alice 的 Bloom filter
    vector<bool> bloomA(optimalFilterSize, false);
    #pragma omp parallel for
    for (auto& p : idxA) {
        bloomA[p.first] = true;
        bloomA[p.second] = true;
    }

    // 7. 初筛 Bob
    vector<int> interB;
    #pragma omp parallel for
    for (int i = 0; i < (int)idxB.size(); ++i) {
        auto [f1, f2] = idxB[i];
        if (bloomA[f1] && bloomA[f2]) interB.push_back(i);
    }
    cout << "疑似交集(Bob):   " << interB.size() << " 个元素" << endl;

    size_t ServerSize = interA.size()*sizeof(pair<int,int>) + interB.size()*sizeof(pair<int,int>);
    double Commu_2 = static_cast<double>(ServerSize) / (1024*1024);
    cout<<"总通信量为: "<<Commu_2<<" MB"<<endl;
    cout<<"---------------------------Server端返回结果给Alice和Bob---------------------------"<<endl;
    auto t_random_begin = high_resolution_clock::now();
    random_device rd_key;
    mt19937 gen_key(rd_key());
    uniform_int_distribution<> dist_key;
    vector<int> keys;
    keys.reserve(optimalFilterSize);
    for(int i=0;i<optimalFilterSize;i++){
        keys.push_back(dist_key(gen_key));
    }
    auto t_random_end = high_resolution_clock::now();
    cout << "离线阶段密钥公开阶段用时:" << duration_cast<milliseconds>(t_random_end-t_random_begin).count() <<"ms"<<endl;
    cout << "------------------------------------------------------------------------------------"<<endl;



    // 8. 从原始数据中提取候选元素值
    vector<uint64_t> keysA, keysB;
    keysA.reserve(interA.size()); keysB.reserve(interB.size());
    #pragma omp parallel for
    for (int idx : interA) {
        uint64_t v = 0;
        for (char c : aliceLines[idx]) v = v * 10 + (c - '0');
        keysA.push_back(v);
    }
    #pragma omp parallel for
    for (int idx : interB) {
        uint64_t v = 0;
        for (char c : bobLines[idx]) v = v * 10 + (c - '0');
        keysB.push_back(v);
    }
    int cntA = keysA.size();
    int cntB = keysB.size();

    // 9. Alice 端 EOPaXoS 编码
    int fieldSize = 2;
    int fieldBytes = (fieldSize + 7) / 8;
    int zeroBits = 8 - (fieldSize % 8);
    vector<uint8_t> vals(cntA * fieldBytes);
    // 初始化 vals（原 EOOPSI 代码中全置 0）
    #pragma omp parallel for
    for (int i = 0; i < cntA; ++i) {
        vals[(i+1) * fieldBytes - 1] >>= zeroBits;
    }

    ObliviousDictionary* dic = new ObliviousDictionary(cntA, fieldSize, 60);
    int tableSize = dic->getTableSize();
    dic->setKeysAndVals(keysA, vals);
    dic->init(cntA);
    dic->fillTables();
    auto t3 = high_resolution_clock::now();
    dic->peeling();
    dic->generateExternalToolValues();
    dic->unpeeling();
    auto t4 = high_resolution_clock::now();
    cout << "EOPaXoS 编码时间: "
         << duration_cast<milliseconds>(t4 - t3).count() << " ms" << endl;
    cout << "-------------------------------Alice编码过程结束--------------------------------"<<endl;

    // 10. Bob 端构建 s 并计算 XOR 值
    vector<uint64_t> s(tableSize);
    random_device rdv;
    mt19937_64 gen(rdv());
    uniform_int_distribution<uint64_t> dis;
    #pragma omp parallel for
    for (int i = 0; i < tableSize; ++i) s[i] = dis(gen);
    

    vector<uint64_t> a = {0x123456789ABCDEF0ULL};
    // 预计算 Bob 的索引到 tableSize
    vector<pair<int,int>> idxBE;
    idxBE.reserve(cntB);
    #pragma omp parallel for
    for (auto v : keysB) {
        string str = to_string(v);
        idxBE.emplace_back(hash1(str) % tableSize,
                         hash2(str) % tableSize);
    }

    auto t5 = high_resolution_clock::now();
    auto v_iB = compute_v(a, keysB, s, idxBE, cntB, 0);
    auto v_jB = compute_v(a, keysB, s, idxBE, cntB, 1);
    vector<uint64_t> xorB(cntB);
    #pragma omp parallel for
    for (int i = 0; i < cntB; ++i) xorB[i] = v_iB[i] ^ v_jB[i];
    auto t6 = high_resolution_clock::now();
    double vib = double(v_iB.size() * sizeof(uint64_t)) / (1024 * 1024);
    double vjb = double(v_jB.size() * sizeof(uint64_t)) / (1024 * 1024);
    cout << "Bob 生成 XOR 值时间: "
         << duration_cast<milliseconds>(t6 - t5).count() << " ms" << endl;
    double commB = double(xorB.size() * sizeof(uint64_t)) / (1024 * 1024);
    cout << "Bob 通信开销: " << commB << " MB" << endl;
    cout << "Bob发送给Server的通信开销: " << (vib+vjb) << " MB" << endl;
    cout << "---------------------------Bob将异或值发送给Alice-----------------------------"<<endl;

    // 11. Alice 端计算并提取真正交集
    vector<pair<int,int>> idxAE;
    idxAE.reserve(cntA);
    #pragma omp parallel for
    for (auto v : keysA) {
        string str = to_string(v);
        idxAE.emplace_back(hash1(str) % tableSize,
                         hash2(str) % tableSize);
    }
    auto t7 = high_resolution_clock::now();

    auto v_iA = compute_v(a, keysA, s, idxAE, cntA, 0);
    auto v_jA = compute_v(a, keysA, s, idxAE, cntA, 1);
    vector<uint64_t> xorA(cntA);
    #pragma omp parallel for
    for (int i = 0; i < cntA; ++i) xorA[i] = v_iA[i] ^ v_jA[i];
    auto t8 = high_resolution_clock::now();

    //新增+修改
    // std::set<uint64_t> st(xorB.begin(), xorB.end());
    unordered_set<uint64_t> st(xorB.begin(), xorB.end());
    

    vector<uint64_t> intersection;
    #pragma omp parallel for
    for (auto e : xorA) {
        if (st.count(e)) intersection.push_back(e);
    }

    cout << "提取交集时间: "
         << duration_cast<milliseconds>(t8 - t7).count() << " ms" << endl;

    delete dic;
    return 0;
}
