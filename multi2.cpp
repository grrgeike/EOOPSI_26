#include <bits/stdc++.h>
#include <omp.h>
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
        __uint128_t t = (__uint128_t)a * x + b;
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

struct KeyPairPerBin {
    uint64_t s;
    uint64_t a_b;
};
struct KeySet {
    vector<KeyPairPerBin> K;
};

// =============== I/O：读取数据 ===============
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

// =============== 计算布隆过滤器参数 ===============
static size_t calc_mi(size_t ni, double p){
    double m = - double(ni) * log(p) / (log(2.0)*log(2.0));
    return size_t(max(1.0, floor(m)));
}

struct UploadTuple { uint32_t u1, u2; };

// =============== PILE（恒等编码） ===============
inline uint64_t encode_x(uint64_t x){ return x; }
inline uint64_t PILE_eval(uint64_t s, uint64_t a_b, uint64_t z){
    return H64(a_b ^ (encode_x(z) & s));
}

// =============== Party结构 ===============
struct Party {
    string filename;
    vector<uint64_t> X;
    size_t n=0, m=0;
    vector<UploadTuple> L;
    vector<uint32_t> I_mark_idx;
    vector<uint64_t> X_tilde;
    size_t comm_upload_bytes=0;
    size_t comm_I_bytes=0;
    size_t comm_T_bytes=0;
    long t_upload_ms=0;
    long t_encode_online_ms=0;
};

// =============== 主函数 ===============
int main(int argc, char** argv){
    ios::sync_with_stdio(false);

    if(argc < 3){
        cerr<<"Usage: "<<argv[0]<<" <file_P1> <file_P2> ... <file_Pl> [Nmax] [p_false]\n";
        return 1;
    }

    vector<string> files;
    for(int i=1;i<argc;i++){
        string s = argv[i];
        if(s.rfind("-",0)==0) break;
        files.push_back(s);
    }
    size_t Nmax = (argc >= (int)files.size()+2) ? (size_t)strtoull(argv[files.size()+1], nullptr, 10) : (1ull<<26);
    double p_false = (argc >= (int)files.size()+3) ? strtod(argv[files.size()+2], nullptr) : 1e-1;

    const size_t L = files.size();
    if(L < 2){
        cerr<<"Need at least 2 parties.\n";
        return 1;
    }

    // ========== 初始化参数 ==========
    TTimer tim; tim.tic();
    PublicParams pp;
    pp.lambda=128; pp.kappa=128;
    pp.P = 0xffffffff00000001ULL;
    pp.p_false = p_false;
    std::mt19937_64 gen(1234567);
    auto rndP = [&](){ std::uniform_int_distribution<uint64_t> d(1, pp.P-2); return d(gen); };
    uint64_t a1 = rndP(), b1 = rndP();
    uint64_t a2 = rndP(), b2 = rndP();
    long t_setup_ms = tim.toc_ms();

    // ========== 读取数据 ==========
    vector<Party> parties(L);
    for(size_t i=0;i<L;i++){
        parties[i].filename = files[i];
        if(!load_lines(parties[i].filename, Nmax, parties[i].X)){
            cerr<<"open "<<parties[i].filename<<" failed\n";
            return 1;
        }
        parties[i].n = parties[i].X.size();
    }
    cerr<<"Loaded parties: ";
    for(size_t i=0;i<L;i++) cerr<<"P"<<(i+1)<<"="<<parties[i].n<<(i+1==L?'\n':' ');

    // ========== 构造哈希 ==========
    size_t m1 = 0;
    parties[0].m = calc_mi(parties[0].n, pp.p_false);
    m1 = parties[0].m;
    pp.h1 = LinearHash{ a1, b1, pp.P, m1 };
    pp.h2 = LinearHash{ a2, b2, pp.P, m1 };

    vector<LinearHash> g1(L), g2(L);
    g1[0] = pp.h1; g2[0] = pp.h2;
    for(size_t i=1;i<L;i++){
        parties[i].m = calc_mi(parties[i].n, pp.p_false);
        g1[i] = LinearHash{ a1, b1, pp.P, parties[i].m };
        g2[i] = LinearHash{ a2, b2, pp.P, parties[i].m };
    }

    // ========== 上传 ==========
    tim.tic();
    auto& P1 = parties[0];
    P1.L.reserve(P1.n);
    #pragma omp parallel
    {
        vector<UploadTuple> loc; loc.reserve(1024);
        #pragma omp for nowait
        for(long long i=0;i<(long long)P1.n;i++){
            uint64_t u1 = pp.h1(P1.X[i]);
            uint64_t u2 = pp.h2(P1.X[i]);
            loc.push_back(UploadTuple{(uint32_t)u1,(uint32_t)u2});
        }
        #pragma omp critical
        P1.L.insert(P1.L.end(), loc.begin(), loc.end());
    }
    P1.comm_upload_bytes = P1.L.size() * sizeof(UploadTuple);

    for(size_t pi=1; pi<L; ++pi){
        auto& P = parties[pi];
        tim.tic();
        P.L.reserve(P.n);
        #pragma omp parallel
        {
            vector<UploadTuple> loc; loc.reserve(1024);
            #pragma omp for nowait
            for(long long i=0;i<(long long)P.n;i++){
                uint64_t u1 = g1[pi](P.X[i]);
                uint64_t u2 = g2[pi](P.X[i]);
                loc.push_back(UploadTuple{(uint32_t)u1,(uint32_t)u2});
            }
            #pragma omp critical
            P.L.insert(P.L.end(), loc.begin(), loc.end());
        }
        P.t_upload_ms = tim.toc_ms();
        P.comm_upload_bytes = P.L.size() * sizeof(UploadTuple);
    }

    // ========== 预筛 ==========
    tim.tic();
    vector<uint8_t> mark1(parties[0].n, 0);
    size_t total_pairs = 0;
    for(size_t pi=1; pi<L; ++pi){
        auto& Pi = parties[pi];
        size_t g = std::gcd(P1.m, Pi.m);
        unordered_map<uint64_t, vector<uint32_t>> bucket;
        bucket.reserve(Pi.L.size()*1.3);
        for(uint32_t j=0; j<Pi.L.size(); ++j){
            uint64_t key = (uint64_t)(Pi.L[j].u1 % g) << 32 | (uint64_t)(Pi.L[j].u2 % g);
            bucket[key].push_back(j);
        }
        vector<uint8_t> mark_i(Pi.n, 0);
        for(uint32_t i=0; i<P1.L.size(); ++i){
            uint64_t key = (uint64_t)(P1.L[i].u1 % g) << 32 | (uint64_t)(P1.L[i].u2 % g);
            auto it = bucket.find(key);
            if(it==bucket.end()) continue;
            for(uint32_t j: it->second){
                mark1[i] = 1;
                mark_i[j] = 1;
                ++total_pairs;
            }
        }
        for(uint32_t j=0;j<Pi.n;++j) if(mark_i[j]) Pi.I_mark_idx.push_back(j);
    }
    for(uint32_t i=0;i<P1.n;++i) if(mark1[i]) P1.I_mark_idx.push_back(i);
    long t_prescreen_ms = tim.toc_ms();

    // ========== KeyGen ==========
    tim.tic();
    KeySet KS; KS.K.resize(m1);
    std::mt19937_64 gen2(20251019);
    std::uniform_int_distribution<uint64_t> U64;
    uint64_t global_s = U64(gen2);
    for(size_t b=0;b<m1;++b){
        KS.K[b].s   = global_s;
        KS.K[b].a_b = U64(gen2);
    }
    long t_keygen_ms = tim.toc_ms();

    // ========== 后处理 ==========
    tim.tic();
    for(size_t pi=0; pi<L; ++pi){
        auto& P = parties[pi];
        P.X_tilde.reserve(P.I_mark_idx.size());
        for(uint32_t idx: P.I_mark_idx) P.X_tilde.push_back(P.X[idx]);
    }
    long t_post_ms = tim.toc_ms();

    // ========== 在线阶段 ==========
    tim.tic();
    vector<uint64_t> Tprime; Tprime.reserve(P1.X_tilde.size());
    #pragma omp parallel
    {
        vector<uint64_t> loc; loc.reserve(1024);
        #pragma omp for nowait
        for(long long i=0;i<(long long)P1.X_tilde.size();++i){
            uint64_t x = P1.X_tilde[i];
            uint64_t b1 = pp.h1(x);
            uint64_t b2 = pp.h2(x);
            uint64_t t1 = PILE_eval(KS.K[b1].s, KS.K[b1].a_b, x);
            uint64_t t2 = PILE_eval(KS.K[b2].s, KS.K[b2].a_b, x);
            loc.push_back(t1 ^ t2);
        }
        #pragma omp critical
        Tprime.insert(Tprime.end(), loc.begin(), loc.end());
    }
    long t_online_P1_ms = tim.toc_ms();

    vector<vector<uint64_t>> T_all(L);
    size_t bytes_T_all = 0;
    for(size_t pi=1; pi<L; ++pi){
        auto& P = parties[pi];
        tim.tic();
        auto& T = T_all[pi];
        T.reserve(P.X_tilde.size());
        #pragma omp parallel
        {
            vector<uint64_t> loc; loc.reserve(1024);
            #pragma omp for nowait
            for(long long i=0;i<(long long)P.X_tilde.size();++i){
                uint64_t x = P.X_tilde[i];
                uint64_t u1 = ( (__uint128_t)a1 * x + b1 ) % pp.P; u1 %= m1;
                uint64_t u2 = ( (__uint128_t)a2 * x + b2 ) % pp.P; u2 %= m1;
                uint64_t c1 = PILE_eval(KS.K[u1].s, KS.K[u1].a_b, x);
                uint64_t c2 = PILE_eval(KS.K[u2].s, KS.K[u2].a_b, x);
                loc.push_back(c1 ^ c2);
            }
            #pragma omp critical
            T.insert(T.end(), loc.begin(), loc.end());
        }
        P.t_encode_online_ms = tim.toc_ms();
        P.comm_T_bytes = T.size() * sizeof(uint64_t);
        bytes_T_all += P.comm_T_bytes;
    }

    tim.tic();
    size_t total_T = 0;
    for(size_t pi=1; pi<L; ++pi) total_T += T_all[pi].size();
    unordered_multiset<uint64_t> ST; ST.reserve(total_T*2);
    for(size_t pi=1; pi<L; ++pi){
        for(auto v: T_all[pi]) ST.insert(v);
    }
    vector<uint64_t> Intersection;
    Intersection.reserve(min(Tprime.size(), total_T));
    for(auto v: Tprime){
        auto it = ST.find(v);
        if(it!=ST.end()){ Intersection.push_back(v); ST.erase(it); }
    }
    long t_extract_ms = tim.toc_ms();

    auto MB = [](double bytes){ return bytes/1024.0/1024.0; };

    // ========== 输出 ==========
    cout.setf(std::ios::fixed); cout<<setprecision(3);
    cout<<"\n==== OFFLINE ====\n";
    cout<<"Setup: "<<t_setup_ms<<" ms\n";
    cout<<"Pre-screen: "<<t_prescreen_ms<<" ms\n";
    cout<<"KeyGen: "<<t_keygen_ms<<" ms\n";
    cout<<"Post-process: "<<t_post_ms<<" ms\n";
    cout<<"==== ONLINE ====\n";
    cout<<"P1 encode T': "<<t_online_P1_ms<<" ms\n";
    cout<<"Extract I: "<<t_extract_ms<<" ms, |I|="<<Intersection.size()<<"\n";
    cout<<"==== PARAMS ====\n";
    cout<<"L="<<L<<", m1="<<m1;
    for(size_t pi=1;pi<L;++pi){
        size_t g = std::gcd(m1, parties[pi].m);
        cout<<", m"<<(pi+1)<<"="<<parties[pi].m<<"(gcd="<<g<<")";
    }
    cout<<"\n";
    return 0;
}
