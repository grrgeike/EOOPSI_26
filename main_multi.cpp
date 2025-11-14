#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

// =============== 计时工具 ===============
struct TTimer {
    chrono::high_resolution_clock::time_point s;
    void tic(){ s = chrono::high_resolution_clock::now(); }
    long toc_ms() const {
        auto e = chrono::high_resolution_clock::now();
        return chrono::duration_cast<chrono::milliseconds>(e - s).count();
    }
};

// =============== 64-bit splitmix 哈希 ===============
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

// =============== 线性哈希族 h(x) = (a*x + b) mod P  then mod m ===============
struct LinearHash {
    uint64_t a, b, P, m;
    inline uint64_t operator()(uint64_t x) const {
        __uint128_t t = ( __uint128_t)a * x + b;
        uint64_t modP = (uint64_t)(t % P);
        return modP % m;
    }
};

// =============== 公共参数 ===============
struct PublicParams {
    uint64_t lambda, kappa, P;
    LinearHash h_base1, h_base2; // 仅保存 a,b,P；m 由各方单独设置
    double p_false;
};

// =============== PILE（D=Id）的最小实例 ===============
inline uint64_t encode_x(uint64_t x){ return x; }
inline uint64_t PILE_eval(uint64_t s, uint64_t a_b, uint64_t z){
    return H64(a_b ^ (encode_x(z) & s));
}

struct KeyPairPerBin { uint64_t s, a_b; };
struct KeySet { vector<KeyPairPerBin> K; };

// =============== OPRF（1-out-of-2 OT 理想等价，最简实现） ===============
// 本实现里 OPRF 只保留线性效果：返回 Δ·u（在 2^64 环上相乘）。
struct CS1_OPRF {
    uint64_t Delta; // 全局非零
    void setup(uint64_t seed=20251107){
        std::mt19937_64 gen(seed);
        std::uniform_int_distribution<uint64_t> U64;
        do { Delta = U64(gen); } while(Delta==0ULL);
    }
    inline uint64_t mask(uint64_t u) const { return Delta * u; }
};

// =============== I/O：读取数据（每行字符串 → 64bit 哈希）===============
static bool load_lines(const string& path, vector<uint64_t>& out){
    ifstream fin(path);
    if(!fin.is_open()) return false;
    string line;
    out.clear();
    while(getline(fin,line)){
        if(line.empty()) continue;
        uint64_t x = H64_pair(0xABCDEFu, std::hash<string>{}(line));
        out.push_back(x);
    }
    return true;
}

// =============== Bloom Filter 位长公式（通用） ===============
static size_t calc_mi(size_t ni, double p){
    if(ni==0) return 1;
    double m = - double(ni) * log(p) / (log(2.0)*log(2.0));
    return size_t(max(1.0, floor(m)));
}

struct UploadTuple { uint32_t u1, u2; };
struct MaskedTuple { uint32_t u1p, u2p; };

// =============== 主流程（多方） ===============
int main(int argc, char** argv){
    ios::sync_with_stdio(false);
    if(argc < 3){
        cerr<<"Usage: "<<argv[0]<<" <L>=#parties path1 path2 ... pathL\n";
        return 1;
    }
    int L = atoi(argv[1]);
    if(L < 2 || argc != 2 + L){
        cerr<<"Error: L must be >=2 and provide L paths.\n";
        return 1;
    }
    vector<string> paths(L);
    for(int i=0;i<L;i++) paths[i] = argv[2+i];

    // ---------- 读取各方数据 ----------
    TTimer tim;
    tim.tic();
    vector<vector<uint64_t>> X(L);
    size_t n_max = 0, n_min = (size_t)-1;
    for(int i=0;i<L;i++){
        if(!load_lines(paths[i], X[i])){
            cerr<<"Open failed: "<<paths[i]<<"\n";
            return 1;
        }
        n_max = max(n_max, X[i].size());
        n_min = min(n_min, X[i].size());
    }
    long t_load = tim.toc_ms();
    cerr<<"Loaded L="<<L<<", sizes: ";
    for(int i=0;i<L;i++) cerr<<(i? ",":"")<<X[i].size();
    cerr<<"\n";

    // ---------- Step 1. 初始化公共参数 ----------
    tim.tic();
    PublicParams pp;
    pp.lambda=128; pp.kappa=128;
    pp.P = 0xffffffff00000001ULL; // 64-bit 大素近似（演示用）
    pp.p_false = 1e-1;
    // 随机化 a,b（各方复用相同的 a,b,P，只是 m 不同）
    std::mt19937_64 gen(1234567);
    auto rndP = [&](){ std::uniform_int_distribution<uint64_t> d(1, pp.P-2); return d(gen); };
    pp.h_base1 = LinearHash{ rndP(), rndP(), pp.P, /*m占位*/1 };
    pp.h_base2 = LinearHash{ rndP(), rndP(), pp.P, /*m占位*/1 };
    long t_step1 = tim.toc_ms();

    // ---------- Step 2. 各方本地映射 u1,u2 ----------
    tim.tic();
    vector<size_t> m(L);
    vector<LinearHash> h1(L), h2(L);
    vector<vector<UploadTuple>> Ltuple(L);

    for(int i=0;i<L;i++){
        size_t ni = X[i].size();
        m[i] = calc_mi(ni, pp.p_false);
        h1[i] = LinearHash{ pp.h_base1.a, pp.h_base1.b, pp.h_base1.P, m[i] };
        h2[i] = LinearHash{ pp.h_base2.a, pp.h_base2.b, pp.h_base2.P, m[i] };

        Ltuple[i].reserve(ni);
        #pragma omp parallel
        {
            vector<UploadTuple> loc; loc.reserve(1024);
            #pragma omp for nowait
            for(long long t=0;t<(long long)ni;t++){
                uint64_t u1 = h1[i](X[i][t]);
                uint64_t u2 = h2[i](X[i][t]);
                loc.push_back(UploadTuple{(uint32_t)u1,(uint32_t)u2});
            }
            #pragma omp critical
            Ltuple[i].insert(Ltuple[i].end(), loc.begin(), loc.end());
        }
    }
    long t_step2_map = tim.toc_ms();

    // 基线“明文上传位置元组”的通信统计（仅对比展示）
    auto bytes_plain_positions = [&](){
        size_t sum=0;
        for(int i=0;i<L;i++) sum += Ltuple[i].size() * sizeof(UploadTuple);
        return sum;
    }();

    // ---------- Step 2'. OPRF 掩码，统一至 mod m1 ----------
    tim.tic();
    CS1_OPRF cs1; cs1.setup(998244353ULL);

    const size_t m1 = m[0];
    vector<vector<MaskedTuple>> Mtuple(L);
    for(int i=0;i<L;i++){
        size_t ni = Ltuple[i].size();
        Mtuple[i].reserve(ni);
        #pragma omp parallel
        {
            vector<MaskedTuple> loc; loc.reserve(1024);
            #pragma omp for nowait
            for(long long t=0;t<(long long)ni;t++){
                uint64_t u1p = cs1.mask( (uint64_t)Ltuple[i][t].u1 ) % m1;
                uint64_t u2p = cs1.mask( (uint64_t)Ltuple[i][t].u2 ) % m1;
                loc.push_back(MaskedTuple{ (uint32_t)u1p, (uint32_t)u2p });
            }
            #pragma omp critical
            Mtuple[i].insert(Mtuple[i].end(), loc.begin(), loc.end());
        }
    }
    long t_step2_oprf = tim.toc_ms();

    // ---------- Step 3. 预筛（服务器侧逻辑） ----------
    tim.tic();
    // g = gcd(m1,...,mL)
    size_t g = m1;
    for(int i=1;i<L;i++) g = std::gcd(g, m[i]);

    auto key_of = [&](const MaskedTuple& mt)->uint64_t{
        return ( (uint64_t)(mt.u1p % g) << 32 ) | (uint64_t)(mt.u2p % g);
    };

    // 为 P2..PL 分别建桶： key -> indices
    vector<unordered_map<uint64_t, vector<uint32_t>>> buckets(L);
    for(int i=1;i<L;i++){
        buckets[i].reserve(Mtuple[i].size()*1.3);
        for(uint32_t idx=0; idx<(uint32_t)Mtuple[i].size(); ++idx){
            uint64_t k = key_of(Mtuple[i][idx]);
            buckets[i][k].push_back(idx);
        }
    }

    // 标记：P1 的每个 idx 是否对每个其他方都有命中
    vector<array<uint8_t, 64>> hitFlags(Mtuple[0].size()); // 假设 L<=65；如需更大可改成 vector<uint8_t> 动态
    for(auto &hf: hitFlags) hf.fill(0);

    // 其他各方的标记
    vector<vector<uint8_t>> mark(L);
    for(int i=0;i<L;i++) mark[i].assign(Mtuple[i].size(), 0);

    for(uint32_t i1=0;i1<(uint32_t)Mtuple[0].size(); ++i1){
        uint64_t k = key_of(Mtuple[0][i1]);
        bool ok_all = true;
        for(int p=1;p<L;p++){
            auto it = buckets[p].find(k);
            if(it==buckets[p].end()){ ok_all=false; break; }
            // 标记被命中的那些索引
            for(uint32_t j: it->second) mark[p][j]=1;
            hitFlags[i1][p] = 1;
        }
        if(ok_all){
            mark[0][i1]=1; // P1 仅保留那些“对所有其他方都命中”的元素
        }
    }

    // 组织候选索引 I_i
    vector<vector<uint32_t>> I(L);
    size_t total_I = 0;
    for(int i=0;i<L;i++){
        I[i].reserve(Mtuple[i].size());
        for(uint32_t idx=0; idx<(uint32_t)mark[i].size(); ++idx){
            if(mark[i][idx]) I[i].push_back(idx);
        }
        total_I += I[i].size();
    }
    long t_step3 = tim.toc_ms();

    // ---------- Step 4. KeyGen（S） ----------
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

    // ---------- Step 5. 各方本地后处理（按候选收缩） ----------
    tim.tic();
    vector<vector<uint64_t>> X_tilde(L);
    for(int i=0;i<L;i++){
        X_tilde[i].reserve(I[i].size());
        for(uint32_t idx: I[i]) X_tilde[i].push_back(X[i][idx]);
    }
    long t_step5 = tim.toc_ms();

    // ==================== 在线阶段 ====================
    // P1 生成 T1'；P2..PL 生成 Ti 并“发送给 P1”
    tim.tic();
    vector<uint64_t> T1p; T1p.reserve(X_tilde[0].size());
    #pragma omp parallel
    {
        vector<uint64_t> loc; loc.reserve(1024);
        #pragma omp for nowait
        for(long long i=0;i<(long long)X_tilde[0].size(); ++i){
            uint64_t x = X_tilde[0][i];
            uint64_t b1 = LinearHash{pp.h_base1.a,pp.h_base1.b,pp.h_base1.P,m1}(x);
            uint64_t b2 = LinearHash{pp.h_base2.a,pp.h_base2.b,pp.h_base2.P,m1}(x);
            uint64_t t1 = PILE_eval(KS.K[b1].s, KS.K[b1].a_b, x);
            uint64_t t2 = PILE_eval(KS.K[b2].s, KS.K[b2].a_b, x);
            loc.push_back(t1 ^ t2);
        }
        #pragma omp critical
        T1p.insert(T1p.end(), loc.begin(), loc.end());
    }
    long t_on_p1 = tim.toc_ms();

    tim.tic();
    vector<vector<uint64_t>> T_other(L);
    size_t bytes_T_sum = 0;
    for(int p=1;p<L;p++){
        T_other[p].reserve(X_tilde[p].size());
        #pragma omp parallel
        {
            vector<uint64_t> loc; loc.reserve(1024);
            #pragma omp for nowait
            for(long long i=0;i<(long long)X_tilde[p].size(); ++i){
                uint64_t x = X_tilde[p][i];
                // 注意：统一用 m1（公共域）定位 bin
                uint64_t u1 = LinearHash{pp.h_base1.a,pp.h_base1.b,pp.h_base1.P,m1}(x);
                uint64_t u2 = LinearHash{pp.h_base2.a,pp.h_base2.b,pp.h_base2.P,m1}(x);
                uint64_t c1 = PILE_eval(KS.K[u1].s, KS.K[u1].a_b, x);
                uint64_t c2 = PILE_eval(KS.K[u2].s, KS.K[u2].a_b, x);
                loc.push_back(c1 ^ c2);
            }
            #pragma omp critical
            T_other[p].insert(T_other[p].end(), loc.begin(), loc.end());
        }
        bytes_T_sum += T_other[p].size() * sizeof(uint64_t); // 视为 “Pp -> P1” 的通信
    }
    long t_on_others = tim.toc_ms();

    // P1 做交集（默认各集合内无重复；如有重复可改 multiset 统计）
    tim.tic();
    vector<unordered_set<uint64_t>> S_other(L);
    for(int p=1;p<L;p++){
        S_other[p].reserve(T_other[p].size()*2);
        for(auto v: T_other[p]) S_other[p].insert(v);
    }
    vector<uint64_t> Intersection;
    Intersection.reserve( min_element(X_tilde.begin(), X_tilde.end(),
                            [](auto& a, auto& b){ return a.size()<b.size(); })->size() );
    for(auto v: T1p){
        bool ok = true;
        for(int p=1;p<L && ok;p++){
            if(!S_other[p].count(v)) ok=false;
        }
        if(ok) Intersection.push_back(v);
    }
    long t_on_intersect = tim.toc_ms();

    // ==================== 报表 ====================
    auto MB = [](double bytes){ return bytes/1024.0/1024.0; };
    size_t bytes_K = m1 * sizeof(KeyPairPerBin);
    size_t bytes_I = 0;
    for(int i=0;i<L;i++) bytes_I += I[i].size() * sizeof(uint32_t);

    cout.setf(std::ios::fixed); cout<<setprecision(3);

    cout<<"\n==== LOAD ====\n";
    cout<<"Read all parties: "<<t_load<<" ms\n";

    cout<<"\n==== OFFLINE ====\n";
    cout<<"Step1 Setup         : "<<t_step1<<" ms\n";
    cout<<"Step2 Map (u1,u2)   : "<<t_step2_map<<" ms\n";
    cout<<"Step2' OPRF masking : "<<t_step2_oprf<<" ms, "
        <<"plain-comm(eqv)="<<MB(bytes_plain_positions)<<" MB (baseline)\n";
    cout<<"Step3 Pre-screen    : "<<t_step3<<" ms\n";
    cout<<"Step4 KeyGen        : "<<t_step4<<" ms, |K|="<<m1
        <<", comm(K)="<<MB(bytes_K)<<" MB (S->all)\n";
    cout<<"Step5 Post-process  : "<<t_step5<<" ms\n";

    cout<<"\nCandidates |X_i~|:\n";
    for(int i=0;i<L;i++){
        cout<<"  P"<<(i+1)<<": "<<X_tilde[i].size()<<"\n";
    }
    cout<<"comm(I~) total      : "<<MB(bytes_I)<<" MB (S->all)\n";

    cout<<"\n==== ONLINE ====\n";
    cout<<"P1 encode T'        : "<<t_on_p1<<" ms\n";
    cout<<"P2..PL encode T     : "<<t_on_others<<" ms, comm(sum T)="<<MB(bytes_T_sum)<<" MB (others->P1)\n";
    cout<<"P1 intersect        : "<<t_on_intersect<<" ms\n";

    cout<<"\n==== RESULT ====\n";
    cout<<"|I (tokens)|        : "<<Intersection.size()<<"\n";

    cout<<"\n==== PARAMS ====\n";
    cout<<"L="<<L<<", m1="<<m1<<", g=gcd(all m_i)="<<g<<", p_false="<<pp.p_false<<"\n";
    cout<<"m_i list            : ";
    for(int i=0;i<L;i++) cout<<(i? ", ":"")<<m[i];
    cout<<"\n[CS1] Delta(non-zero)=0x"<<std::hex<<cs1.Delta<<std::dec<<"\n";

    return 0;
}
