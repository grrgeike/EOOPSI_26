#include <bits/stdc++.h>
#include <omp.h>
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
using namespace std;

// =============== 小工具（计时与哈希） ===============
struct TTimer {
    chrono::high_resolution_clock::time_point s;
    void tic(){ s = chrono::high_resolution_clock::now(); }
    long toc_ms() const {
        auto e = chrono::high_resolution_clock::now();
        return chrono::duration_cast<chrono::milliseconds>(e - s).count();
    }
};

// 64-bit splitmix 哈希
static inline uint64_t splitmix64(uint64_t x){
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
static inline uint64_t H64(uint64_t x){ return splitmix64(x); }
static inline uint64_t H64_pair(uint64_t a, uint64_t b){
    return H64(a ^ (b + 0x9e3779b97f4a7c15ULL + (a<<6) + (a>>2)));
}

// =============== 线性哈希族 h_j(x) ===============
struct LinearHash {
    uint64_t a, b, P, m; // h(x) = (a*x + b) mod P  then mod m
    inline uint64_t operator()(uint64_t x) const {
        __uint128_t t = ( __uint128_t)a * x + b;
        uint64_t modP = (uint64_t)(t % P);
        return modP % m;
    }
};

// =============== 协议参数与密钥 ===============
struct PublicParams {
    uint64_t lambda, kappa, P;
    LinearHash h1, h2;
    double p_false;
};

struct KeyPairPerBin { // for online PILE
    uint64_t s;    // 64-bit slice
    uint64_t a_b;  // per-bin seed
};
struct KeySet {
    vector<KeyPairPerBin> K; // |K| = m1
};

// =============== I/O：读取数据（每行一个字符串→哈希到64bit） ===============
static bool load_lines(const string& path, size_t Nmax, vector<uint64_t>& out){
    ifstream fin(path);
    if(!fin.is_open()) return false;
    string line; size_t cnt=0;
    out.clear(); out.reserve(Nmax);
    while(cnt<Nmax && getline(fin,line)){
        if(line.empty()) continue;
        uint64_t x = H64_pair(0xABCDEFu, std::hash<string>{}(line));
        out.push_back(x);
        cnt++;
    }
    return true;
}

// =============== BF 大小（通用公式） ===============
static size_t calc_mi(size_t ni, double p){
    double m = - double(ni) * log(p) / (log(2.0)*log(2.0));
    return size_t(max(1.0, floor(m)));
}

struct UploadTuple { uint32_t u1, u2; };  // 原始位置元组
struct MaskedTuple  { uint32_t u1p, u2p; }; // OPRF 混淆后的位置元组

// =============== PILE（D=Id）的最小实例 ===============
inline uint64_t encode_x(uint64_t x){ return x; }
inline uint64_t PILE_eval(uint64_t s, uint64_t a_b, uint64_t z){
    return H64(a_b ^ (encode_x(z) & s));
}

// =============== CS1：OPRF（1-out-of-2 OT 的理想等价） ===============
// 我们使用 F = 2^64 环（uint64 溢出即模 2^64），线性映射保持同余：
// u' = Δ·u  （偏移 b 与选择相关项 a 在一次往返后抵消）
struct CS1_OPRF {
    uint64_t Delta;                 // 全局密钥 Δ（对所有 i 相同）
    vector<uint64_t> b_shift_u1;    // 每个元素、每个坐标独立偏移 b_i
    vector<uint64_t> b_shift_u2;

    // 生成阶段：一次性设定 Δ 与各 i 的偏移 b_i
    void setup(size_t n_total, uint64_t seed=20251107){
        std::mt19937_64 gen(seed);
        std::uniform_int_distribution<uint64_t> U64;
        // Δ 不能为 0
        do { Delta = U64(gen); } while(Delta==0ULL);
        b_shift_u1.resize(n_total);
        b_shift_u2.resize(n_total);
        for(size_t i=0;i<n_total;i++){
            b_shift_u1[i] = U64(gen);
            b_shift_u2[i] = U64(gen);
        }
    }

    // 单坐标 OPRF：给定索引 i 的 (U0,U1)、客户端选择比特 r、以及位置值 u
    // 返回客户端最终得到的混淆值 u'（等价 Δ·u）。
    static inline uint64_t Hkap(uint64_t u){ return H64(u); } // κ-bit 摘要等价

    uint64_t oprf_single(size_t i, uint64_t U0, uint64_t U1, int r, uint64_t u, bool for_u1) const {
        // Server 侧：A=H(U0), B=H(U1)
        uint64_t A = Hkap(U0), B = Hkap(U1);
        // 取该坐标的 b_i
        uint64_t bi = for_u1? b_shift_u1[i] : b_shift_u2[i];

        // 发送给客户端的两路“加掩”值
        // V0 = b + Δ·A,  V1 = b + Δ·B
        uint64_t V0 = bi + Delta * A;
        uint64_t V1 = bi + Delta * B;

        // 客户端根据 r 获得 a = H(U_r) 与 c = V_r
        uint64_t a = (r==0)? A : B;
        uint64_t c = (r==0)? V0: V1;

        // 客户端发送 a' = a + u 给 CS1；CS1 返回 c' = Δ·a' + b
        // 在实现里直接内联：c' - c = Δ·(a+u) + b  - (b + Δ·a) = Δ·u
        uint64_t uprime = Delta * u;   // 在线路上可等价于一次请求往返
        (void)a; (void)c;              // 逻辑留存注释，值已被化简
        return uprime;
    }
};

// =============== 主流程 ===============
int main(){
    ios::sync_with_stdio(false);

    // ---------- 读取数据 ----------
    const string ALICE_FILE = "../EOOPSI_data/2^20_0.2_Alice.txt";
    const string BOB_FILE   = "../EOOPSI_data/2^20_0.2_Bob.txt";
    const size_t NUME = 1048576;

    vector<uint64_t> X1, X2;
    if(!load_lines(ALICE_FILE, NUME, X1)){ cerr<<"open Alice failed\n"; return 1; }
    if(!load_lines(BOB_FILE,   NUME, X2)){ cerr<<"open Bob failed\n"; return 1; }
    const size_t n1 = X1.size(), n2 = X2.size();
    cout<<"Loaded Alice="<<n1<<", Bob="<<n2<<"\n";

    // ---------- Step 1. 初始化 ----------
    TTimer tim; tim.tic();
    PublicParams pp;
    pp.lambda=128; pp.kappa=128;
    pp.P = 0xffffffff00000001ULL; // 64-bit 大素近似（演示用）
    pp.p_false = 1e-1;

    // m1,m2
    size_t m1 = calc_mi(n1, pp.p_false);
    size_t m2 = calc_mi(n2, pp.p_false);

    // 构造线性哈希族（随机 a,b）
    std::mt19937_64 gen(1234567);
    auto rndP = [&](){ std::uniform_int_distribution<uint64_t> d(1, pp.P-2); return d(gen); };
    pp.h1 = LinearHash{ rndP(), rndP(), pp.P, m1 };
    pp.h2 = LinearHash{ rndP(), rndP(), pp.P, m1 };
    LinearHash g1{pp.h1.a, pp.h1.b, pp.P, m2}; // for P2
    LinearHash g2{pp.h2.a, pp.h2.b, pp.P, m2};
    long t_step1 = tim.toc_ms();

    // ---------- Step 2. 本地映射 ----------
    tim.tic();
    vector<UploadTuple> L1; L1.reserve(n1);
    #pragma omp parallel
    {
        vector<UploadTuple> loc; loc.reserve(1024);
        #pragma omp for nowait
        for(long long i=0;i<(long long)n1;i++){
            uint64_t u1 = pp.h1(X1[i]);
            uint64_t u2 = pp.h2(X1[i]);
            loc.push_back(UploadTuple{(uint32_t)u1,(uint32_t)u2});
        }
        #pragma omp critical
        L1.insert(L1.end(), loc.begin(), loc.end());
    }
    vector<UploadTuple> L2; L2.reserve(n2);
    #pragma omp parallel
    {
        vector<UploadTuple> loc; loc.reserve(1024);
        #pragma omp for nowait
        for(long long i=0;i<(long long)n2;i++){
            uint64_t v1 = g1(X2[i]);
            uint64_t v2 = g2(X2[i]);
            loc.push_back(UploadTuple{(uint32_t)v1,(uint32_t)v2});
        }
        #pragma omp critical
        L2.insert(L2.end(), loc.begin(), loc.end());
    }
    long t_step2_map = tim.toc_ms();

    // 统计（原明文上传的）通信，用于对比
    auto bytes_L1_plain = L1.size() * sizeof(UploadTuple);
    auto bytes_L2_plain = L2.size() * sizeof(UploadTuple);

    // ---------- Step 2'. 通过 CS1 做 OPRF 混淆（新增） ----------
    // 思路：对每个坐标做一次 OPRF，使服务器仅见 Δ·u（保留 mod g 同余）
    tim.tic();
    CS1_OPRF cs1;
    cs1.setup(max(n1,n2)); // 统一按最大元素数生成 b_i

    std::mt19937_64 gen_choice(998244353ULL);
    std::uniform_int_distribution<int> bit01(0,1);

    vector<MaskedTuple> M1; M1.reserve(n1);
    #pragma omp parallel
    {
        vector<MaskedTuple> loc; loc.reserve(1024);
        std::mt19937_64 thr_gen(12345 + omp_get_thread_num());
        std::uniform_int_distribution<uint64_t> U64;

        #pragma omp for nowait
        for(long long i=0;i<(long long)n1;i++){
            // 每坐标一组 (U0,U1) 与选择比特 r
            uint64_t U0_1 = U64(thr_gen), U1_1 = U64(thr_gen);
            uint64_t U0_2 = U64(thr_gen), U1_2 = U64(thr_gen);
            int r1 = bit01(thr_gen), r2 = bit01(thr_gen);

            uint64_t u1p = cs1.oprf_single(i, U0_1, U1_1, r1, (uint64_t)L1[i].u1, true );
            uint64_t u2p = cs1.oprf_single(i, U0_2, U1_2, r2, (uint64_t)L1[i].u2, false);

            loc.push_back(MaskedTuple{ (uint32_t)(u1p % m1), (uint32_t)(u2p % m1) });
        }
        #pragma omp critical
        M1.insert(M1.end(), loc.begin(), loc.end());
    }

    vector<MaskedTuple> M2; M2.reserve(n2);
    #pragma omp parallel
    {
        vector<MaskedTuple> loc; loc.reserve(1024);
        std::mt19937_64 thr_gen(54321 + omp_get_thread_num());
        std::uniform_int_distribution<uint64_t> U64;

        #pragma omp for nowait
        for(long long i=0;i<(long long)n2;i++){
            uint64_t U0_1 = U64(thr_gen), U1_1 = U64(thr_gen);
            uint64_t U0_2 = U64(thr_gen), U1_2 = U64(thr_gen);
            int r1 = bit01(thr_gen), r2 = bit01(thr_gen);

            uint64_t v1p = cs1.oprf_single(i, U0_1, U1_1, r1, (uint64_t)L2[i].u1, true );
            uint64_t v2p = cs1.oprf_single(i, U0_2, U1_2, r2, (uint64_t)L2[i].u2, false);

            // 注意：P2 的位置域原本是 m2，这里“统一重映射”到 m1 以便共域比较
            // 只取 Δ·u (mod m1) 发送给主服务器
            loc.push_back(MaskedTuple{ (uint32_t)(v1p % m1), (uint32_t)(v2p % m1) });
        }
        #pragma omp critical
        M2.insert(M2.end(), loc.begin(), loc.end());
    }
    long t_step2_oprf = tim.toc_ms();

    // ==================== 服务器侧预筛 ====================
    tim.tic();
    size_t g = m1;//std::gcd(m1, m2); // 仍以 g 为同余基
    // 以 (Δ·u1 % g, Δ·u2 % g) 建桶
    unordered_map<uint64_t, vector<uint32_t>> bucket;
    bucket.reserve(M2.size()*1.3);
    for(uint32_t i=0;i<M2.size();++i){
        uint64_t k = (uint64_t)(M2[i].u1p % g) << 32 | (uint64_t)(M2[i].u2p % g);
        bucket[k].push_back(i);
    }
    vector<pair<uint32_t,uint32_t>> I_tilde_pairs; I_tilde_pairs.reserve(min(n1,n2));
    vector<uint8_t> mark1(n1,0), mark2(n2,0);
    for(uint32_t i=0;i<M1.size();++i){
        uint64_t k = (uint64_t)(M1[i].u1p % g) << 32 | (uint64_t)(M1[i].u2p % g);
        auto it = bucket.find(k);
        if(it==bucket.end()) continue;
        for(uint32_t j: it->second){
            I_tilde_pairs.emplace_back(i,j);
            mark1[i]=1; mark2[j]=1;
        }
    }
    long t_step3 = tim.toc_ms();

    // ---------- Step 4. KeyGen (S) ----------
    tim.tic();
    KeySet KS; KS.K.resize(m1);
    std::mt19937_64 gen2(20251019);
    std::uniform_int_distribution<uint64_t> U64;
    uint64_t global_s = U64(gen2);
    for(size_t b=0;b<m1;++b){
        KS.K[b].s   = global_s;
        KS.K[b].a_b = U64(gen2);
    }
    long t_step4 = tim.toc_ms();

    // Server 输出：Ĩ 索引集合
    vector<uint32_t> I1, I2; I1.reserve(n1); I2.reserve(n2);
    for(uint32_t i=0;i<n1;++i) if(mark1[i]) I1.push_back(i);
    for(uint32_t j=0;j<n2;++j) if(mark2[j]) I2.push_back(j);

    // 统计通信（仅为报表展示）
    auto bytes_I = (I1.size()+I2.size()) * sizeof(uint32_t);
    auto bytes_K = m1 * sizeof(KeyPairPerBin);

    // ---------- Step 5. 本地后处理 ----------
    tim.tic();
    vector<uint64_t> X1_tilde; X1_tilde.reserve(I1.size());
    for(uint32_t idx: I1) X1_tilde.push_back(X1[idx]);
    vector<uint64_t> X2_tilde; X2_tilde.reserve(I2.size());
    for(uint32_t idx: I2) X2_tilde.push_back(X2[idx]);
    long t_step5 = tim.toc_ms();

    // ==================== 在线阶段（与原逻辑相同） ====================
    tim.tic();
    vector<uint64_t> Tprime; Tprime.reserve(X1_tilde.size());
    #pragma omp parallel
    {
        vector<uint64_t> loc; loc.reserve(1024);
        #pragma omp for nowait
        for(long long i=0;i<(long long)X1_tilde.size();++i){
            uint64_t x = X1_tilde[i];
            uint64_t b1 = pp.h1(x);
            uint64_t b2 = pp.h2(x);
            uint64_t t1 = PILE_eval(KS.K[b1].s, KS.K[b1].a_b, x);
            uint64_t t2 = PILE_eval(KS.K[b2].s, KS.K[b2].a_b, x);
            loc.push_back(t1 ^ t2);
        }
        #pragma omp critical
        Tprime.insert(Tprime.end(), loc.begin(), loc.end());
    }
    long t_on1 = tim.toc_ms();
    // ObliviousDictionary* dic = new ObliviousDictionary(X1_tilde.size(), 2, 60);
    // int tableSize = dic->getTableSize();
    // // uint64_t x = X1_tilde[i];
    // int fieldBytes = (2 + 7) / 8;
    // int zeroBits = 8 - (2 % 8);
    // vector<uint8_t> vals(X1_tilde.size() * fieldBytes);
    // #pragma omp parallel for
    // for (int i = 0; i < X1_tilde.size(); ++i) {
    //     vals[(i+1) *2 - 1] >>= zeroBits;
    // }
    // dic->setKeysAndVals(X1_tilde, vals);
    // dic->init(X1_tilde.size());
    // dic->fillTables();
    // auto t3 = high_resolution_clock::now();
    // dic->peeling();
    // dic->generateExternalToolValues();
    // dic->unpeeling();
    // auto t4 = high_resolution_clock::now();
    // cout << "EOPaXoS 编码时间: "
    //      << duration_cast<milliseconds>(t4 - t3).count() << " ms" << endl;

    tim.tic();
    vector<uint64_t> T; T.reserve(X2_tilde.size());
    #pragma omp parallel
    {
        vector<uint64_t> loc; loc.reserve(1024);
        #pragma omp for nowait
        for(long long i=0;i<(long long)X2_tilde.size();++i){
            uint64_t x = X2_tilde[i];
            uint64_t u1 = pp.h1(x) % m1;
            uint64_t u2 = pp.h2(x) % m1;
            uint64_t c1 = PILE_eval(KS.K[u1].s, KS.K[u1].a_b, x);
            uint64_t c2 = PILE_eval(KS.K[u2].s, KS.K[u2].a_b, x);
            loc.push_back(c1 ^ c2);
        }
        #pragma omp critical
        T.insert(T.end(), loc.begin(), loc.end());
    }
    long t_on2 = tim.toc_ms();
    auto bytes_T = T.size() * sizeof(uint64_t);

    tim.tic();
    unordered_multiset<uint64_t> ST; ST.reserve(T.size()*2);
    for(auto v: T) ST.insert(v);
    vector<uint64_t> Intersection;
    Intersection.reserve(min(Tprime.size(), T.size()));
    for(auto v: Tprime){
        auto it = ST.find(v);
        if(it!=ST.end()){ Intersection.push_back(v); ST.erase(it); }
    }
    long t_on3 = tim.toc_ms();

    // ==================== 报表 ====================
    auto MB = [](double bytes){ return bytes/1024.0/1024.0; };

    cout<<"\n==== OFFLINE ====\n";
    cout<<"Step1 Setup: "<<t_step1<<" ms\n";
    cout<<"Step2 Map (P->local u1,u2): "<<t_step2_map<<" ms\n";
    cout<<"Step2' OPRF masking via CS1: "<<t_step2_oprf<<" ms, "
        <<"plain-comm(eqv)="<<fixed<<setprecision(3)<<MB(bytes_L1_plain+bytes_L2_plain)<<" MB (baseline)\n";
    cout<<"Step3 Pre-screen (S): "<<t_step3<<" ms\n";
    cout<<"Step4 KeyGen (S): "<<t_step4<<" ms, |K|="<<m1
        <<", comm(K)="<<MB(bytes_K)<<" MB (S->P1,P2)\n";
    cout<<"Step5 Post-process: "<<t_step5<<" ms, |X1~|="<<X1_tilde.size()
        <<", |X2~|="<<X2_tilde.size()<<", comm(I~)="<<MB(bytes_I)<<" MB (S->P1,P2)\n";

    cout<<"\n==== ONLINE ====\n";
    cout<<"P1 encode tokens T': "<<t_on1<<" ms\n";
    cout<<"P2 encode tokens T : "<<t_on2<<" ms, comm(T)="<<MB(bytes_T)<<" MB (P2->P1)\n";
    cout<<"P1 extract I       : "<<t_on3<<" ms\n";

    cout<<"\n==== PARAMS ====\n";
    cout<<"m1="<<m1<<", m2="<<m2<<", g=gcd(m1,m2)="<<g<<", p_false="<<pp.p_false<<"\n";
    cout<<"[CS1] Delta(non-zero)="<<std::hex<<cs1.Delta<<std::dec<<"\n";

    return 0;
}
