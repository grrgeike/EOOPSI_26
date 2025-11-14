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
#include "xxhash.h"

#define ALICE_FILENAME "data2/2^22_0.6_Alice.txt"
#define BOB_FILENAME "data2/2^22_0.6_Bob_0.txt"
#define NUMELEMENTS    4194304
#define NUM_BOBS 10 

using namespace std;
using namespace std::chrono;



// 两个哈希函数
size_t hash1(const string& data) {
    return XXH64(data.c_str(), data.size(), 0);  // seed = 0
}
size_t hash2(const string& data) {
    return XXH64(data.c_str(), data.size(), 114514);  // seed 不同c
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

int main(int argc, char* argv[]) {
    if (argc != 5) {
        cerr << "用法: ./merged2 <Alice文件路径> <Bob文件路径> <元素个数> <Bob个数>" << endl;
        return 1;
    }

    string alice_filename = argv[1];
    string bob_filename = argv[2];
    int num_elements = stoi(argv[3]);
    int num_bobs = stoi(argv[4]);

    // 1. 读取 Alice/Bob 原始数据到内存
    vector<string> aliceLines; aliceLines.reserve(num_elements);
    
    string line;
    int cnt = 0;
    ifstream fA(alice_filename);
    if (!fA.is_open()) { cerr << "无法打开 Alice 文件!" << endl; return 1; }
    while (getline(fA, line) && cnt < num_elements) { aliceLines.push_back(line); ++cnt; }
    fA.close();

    vector<string> bobRawLines;
    vector<vector<string>> bobLinesList(num_bobs);
    ifstream fB(bob_filename);
    if (!fB.is_open()) {
        cerr << "无法打开 Bob_0 文件！" << endl;
        return 1;
    }
    cnt = 0;
    while (getline(fB, line) && cnt < num_elements) {
        bobRawLines.push_back(line);
        ++cnt;
    }
    fB.close();

    for (int i = 0; i < num_bobs; ++i) {
        bobLinesList[i] = bobRawLines;
    }
    
    

    // 2. 计算 Bloom filter 大小
    int numElements = num_elements;
    double p = 0.0001;
    int optimalFilterSize = -(numElements * log(p)) / pow(log(2), 2);
    cout << "使用布隆过滤器大小: " << optimalFilterSize << " 位" << endl;

    // 3. 对每个Bob生成一个BF_i，并相与生成最后的BF
    vector<vector<bool>> bloomFilters(num_bobs, vector<bool>(optimalFilterSize, false));
    vector<pair<size_t,size_t>> idxA;
    auto t0_0 = high_resolution_clock::now();
    vector<bool> BF(optimalFilterSize, true);  // 初始设为 true，逐步与
    #pragma omp parallel for
    for (int i = 0; i < num_bobs; ++i) {
        for (const string& s : bobLinesList[i]) {
            size_t h1 = hash1(s) % optimalFilterSize;
            size_t h2 = hash2(s) % optimalFilterSize;
            bloomFilters[i][h1] = true;
            bloomFilters[i][h2] = true;
        }
    }
    #pragma omp parallel for
    for (int i = 0; i < num_bobs; ++i) {
        for (int j = 0; j < optimalFilterSize; ++j) {
            BF[j] = BF[j] && bloomFilters[i][j];
        }
    }
    auto t0_1 = high_resolution_clock::now();

    //验证BF是否正确
    // int activeBits = count(BF.begin(), BF.end(), true);
    // cout << "BF中为1的位置数（可能是交集的位置）: " << activeBits << " / " << optimalFilterSize << endl;

    //Alice生成位置元组
    idxA.reserve(aliceLines.size()); 
    #pragma omp parallel for
    for (auto& s : aliceLines) {
        size_t h1 = hash1(s) % optimalFilterSize;
        size_t h2 = hash2(s) % optimalFilterSize;
        #pragma omp critical
        idxA.emplace_back(h1, h2);
    }
    auto t0_2 = high_resolution_clock::now();

    size_t totalSize = idxA.size()*sizeof(pair<int,int>);
    double Commu_1 = static_cast<double>(totalSize) / (1024*1024);
    double Commu_2 = static_cast<double>(optimalFilterSize) / (8 * 1024 * 1024);

    cout<<"Alice: "<<idxA.size()<<"个位置元组         " <<"用时: "
        <<duration_cast<milliseconds>(t0_2 - t0_1).count()
        <<"ms"<<endl; 
    cout<<num_bobs<<"个Bob生成BF                    用时: "
        <<duration_cast<milliseconds>(t0_1 - t0_0).count()/num_bobs
        <<"ms"<<endl; 
    cout<<"总通信量为: "<< fixed << Commu_1+Commu_2*num_bobs <<" MB"<<endl;
    cout<<"------------------------Alice将位置元组发送给Server端,Bob将BF发送给Server端-------------------------"<<endl;

    // 4. Alice侧进行位置筛选，构造interA并标记BF中的-1
    vector<int> interA;
    vector<char> BF2(optimalFilterSize,0);//初始化BF2为0
    vector<char> BFchar(BF.begin(),BF.end());//暂时将BF中的bool转化为char

    auto t1_0 = high_resolution_clock::now();
    #pragma omp parallel for
    for(int i = 0;i < (int)idxA.size();++i){
        auto [f1,f2] = idxA[i];
        if(BFchar[f1] == 1 && BFchar[f2] == 1){
            BFchar[f1] = -1;
            BFchar[f2] = -1;
            interA.push_back(i);//记录Alice的疑似交集元素
        }
    }    
    auto t1_1 = high_resolution_clock::now();

    //5.构造BF2：把-1转为1，其他全设为0
    #pragma omp parallel for
    for(int i = 0;i < optimalFilterSize;++i){
        if(BFchar[i] == -1) BF2[i] = 1;
    }

    size_t interSize = interA.size() * sizeof(int);
    size_t bf2Size = optimalFilterSize * sizeof(char);  // 1 字节位图
    double commu_back = (interSize + bf2Size) / (1024.0 * 1024.0);
   
    cout << "服务器初筛时间为: "
         << duration_cast<milliseconds>(t1_1 - t1_0).count() << " ms" << endl;
    cout << "疑似交集(Alice): " << interA.size() << " 个元素" << endl;
    int activeBF2 = count(BF2.begin(), BF2.end(), 1);
    // cout << "BF2 中为 1 的位置数（可发送给 Bob）: " << activeBF2 << " / " << optimalFilterSize << endl;
    cout << "Server 返回 Alice 和 Bob 的通信量: " << commu_back << " MB" << endl;
    
    cout<<"---------------------------Server端返回结果给Alice和Bob---------------------------"<<endl;
    cout<<"公开信息共有"<<bf2Size/ (1024.0 * 1024.0)<<"MB"<<endl;
    cout<<"----------------------------------------------------------------------------------"<<endl;

    // 6. 从原始数据中提取候选元素值
    vector<uint64_t> keysA;
    vector<vector<uint64_t>> keysBList(num_bobs); 
    keysA.reserve(interA.size()); 
    #pragma omp parallel for
    for (int idx : interA) {
        const string& s = aliceLines[idx];
        uint64_t v = 0;
        for (char c : s) v = v * 10 + (c - '0');  // 假设是纯数字串
        keysA.push_back(v);
    }//构造Alice的keysA
    #pragma omp parallel for
    for (int i = 0; i < num_bobs; ++i) {
        for (const string& s : bobLinesList[i]) {
            size_t h1 = hash1(s) % optimalFilterSize;
            size_t h2 = hash2(s) % optimalFilterSize;
            if (BF2[h1] == 1 && BF2[h2] == 1) {
                uint64_t v = 0;
                for (char c : s) v = v * 10 + (c - '0');
                keysBList[i].push_back(v);
            }
        }
    }//构造每个Bob_i的keysB_i
    int cntA = keysA.size();
    // cout << "Alice 筛选后 keysA 大小: " << cntA << endl;
    // for (int i = 0; i < num_bobs; ++i) {
    //     cout << "Bob[" << i << "] 筛选后 keysB_i 大小: " << keysBList[i].size() << endl;
    // }

    // 7. Alice 端 EOPaXoS 编码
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
    auto t3_0 = high_resolution_clock::now();
    dic->peeling();
    dic->generateExternalToolValues();
    dic->unpeeling();
    auto t3_1 = high_resolution_clock::now();
    cout << "EOPaXoS 编码时间: "
         << duration_cast<milliseconds>(t3_1 - t3_0).count() << " ms" << endl;
    cout << "-------------------------------Alice编码过程结束--------------------------------"<<endl;

    // 8. Bob 端构建 s 并计算 XOR 值
    vector<uint64_t> s(tableSize);
    random_device rdv;
    mt19937_64 gen(rdv());
    uniform_int_distribution<uint64_t> dis;
    #pragma omp parallel for
    for (int i = 0; i < tableSize; ++i) s[i] = dis(gen);

    vector<uint64_t> a = {0x123456789ABCDEF0ULL};
    // 预计算 Bob 的索引到 tableSize
    vector<vector<pair<int, int>>> idxBEList(num_bobs);
    vector<vector<uint64_t>> xorBList(num_bobs);
    auto t4_0 = high_resolution_clock::now();
    for (int i = 0; i < num_bobs; ++i) {
        const vector<uint64_t>& keysB = keysBList[i];
        int cntB = keysB.size();

        // 1. 哈希索引 (idxBE)
        idxBEList[i].reserve(cntB);
        for (auto v : keysB) {
            string str = to_string(v);
            idxBEList[i].emplace_back(
                hash1(str) % tableSize,
                hash2(str) % tableSize
            );
        }

        // 2. 调用 compute_v
        auto v_iB = compute_v(a, keysB, s, idxBEList[i], cntB, 0);
        auto v_jB = compute_v(a, keysB, s, idxBEList[i], cntB, 1);

        // 3. 生成 xorB_i
        xorBList[i].resize(cntB);
        #pragma omp parallel for
        for (int j = 0; j < cntB; ++j)
            xorBList[i][j] = v_iB[j] ^ v_jB[j];
    }
    auto t4_1 = high_resolution_clock::now();
    cout << "Bob方生成 XOR 值时间: "
         << duration_cast<milliseconds>(t4_1 - t4_0).count()/num_bobs << " ms" << endl;
    size_t totalXorSize = 0;
    for (const auto& vec : xorBList)
        totalXorSize += vec.size() * sizeof(uint64_t);
    cout << "所有 Bob 的 XOR 总通信量: " << totalXorSize / (1024.0 * 1024.0) << " MB" << endl;
    cout << "---------------------------Bob将异或值发送给Alice-----------------------------"<<endl;


    // 9. Alice 端计算并提取真正交集
    vector<pair<int,int>> idxAE;
    idxAE.reserve(cntA);
    #pragma omp parallel for
    for (auto v : keysA) {
        string str = to_string(v);
        idxAE.emplace_back(hash1(str) % tableSize,
                         hash2(str) % tableSize);
    }
    auto t5_0 = high_resolution_clock::now();

    auto v_iA = compute_v(a, keysA, s, idxAE, cntA, 0);
    auto v_jA = compute_v(a, keysA, s, idxAE, cntA, 1);
    vector<uint64_t> xorA(cntA);
    #pragma omp parallel for
    for (int i = 0; i < cntA; ++i) xorA[i] = v_iA[i] ^ v_jA[i];
    //对bob异或集合进行合并
    // 初始化：以 xorBList[0] 为基础
    unordered_set<uint64_t> intersection(xorBList[0].begin(), xorBList[0].end());

    // 逐个与后续 xorBList[i] 做交集
    #pragma omp parallel for
    for (int i = 1; i < num_bobs; ++i) {
        unordered_set<uint64_t> current(xorBList[i].begin(), xorBList[i].end());
        unordered_set<uint64_t> new_intersection;

        for (const auto& val : intersection) {
            if (current.count(val)) {
                new_intersection.insert(val);
            }
        }

        intersection.swap(new_intersection);  // 更新交集
        if (intersection.empty()) break;  // 若已为空，无需继续
    }
    auto t5_1 = high_resolution_clock::now();
    // 最终结果转为 vector 形式存储
    vector<uint64_t> xorB(intersection.begin(), intersection.end());
    

    //新增+修改
    // std::set<uint64_t> st(xorB.begin(), xorB.end());

    unordered_set<uint64_t> st(xorB.begin(), xorB.end());
    

    vector<uint64_t> intersection2;
    for (auto e : xorA) {
        if (st.count(e)) intersection2.push_back(e);
    }

    cout << "提取交集时间: "
         << duration_cast<milliseconds>(t5_1 - t5_0).count() << " ms" << endl;


    delete dic;
    return 0;
}
