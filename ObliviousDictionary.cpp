#include <iostream>
#include <NTL/GF2E.h>
#include <NTL/mat_GF2E.h>
#include <NTL/vec_GF2E.h>
#include <chrono>
#include <queue>
#include <atomic>
#include "ObliviousDictionary.h"

  
using namespace std;
using namespace std::chrono;  // 使用std::chrono命名空间


void ObliviousDictionary::createSets(){
    first = unordered_set<uint64_t, Hasher>(hashSize*1.2, Hasher(firstSeed));
    second = unordered_set<uint64_t, Hasher>(hashSize*1.2, Hasher(secondSeed));

    tableRealSize = first.bucket_count();
    cout<<"tableRealSize = "<<tableRealSize<<endl;

//    while(tableRealSize/1.2 < hashSize){
//        first = unordered_set<uint64_t, Hasher>(tableRealSize + 1, Hasher(firstSeed));
//        second = unordered_set<uint64_t, Hasher>(tableRealSize + 1, Hasher(secondSeed));
//
//        tableRealSize = first.bucket_count();
//        cout<<"tableRealSize = "<<tableRealSize<<endl;
//    }

//    hashSize = tableRealSize/1.2;
}

int ObliviousDictionary::dec(uint64_t key, vector<int>& indices){

    //新加+修改
    // memset(indices.data(), 0, indices.size());
    memset(indices.data(), 0, indices.size() * sizeof(int));
    indices[0] = first.bucket(key);
    indices[1] = second.bucket(key);

    int counter = 2;
    auto dhBits = getDHBits(key);
    uint64_t mask = 1;
    for (int j=0; j<gamma; j++){
        if ((dhBits & mask) == 1){
            indices[counter++] = j; //put 1 in the right vertex of the edge
        }
        dhBits = dhBits >> 1;
    }

    return counter;

}

uint64_t ObliviousDictionary::getDHBits(uint64_t key){
    auto bits = DH(key);
    return bits >> (64-gamma);
}

void ObliviousDictionary::init(int count) {

    vals.clear();
    peelingVector.clear();
    peelingCounter = 0;

    vals.reserve(count);

    GF2X temp;

    for (int i=0; i < count; i++){

//        for (int j=0; j<fieldSizeBytes; j++){
//            cout<<"val in bytes = "<<(int)(values[i*fieldSizeBytes + j]) << " ";
//        }
//        cout<<endl;

        GF2XFromBytes(temp, values.data() + i*fieldSizeBytes ,fieldSizeBytes);
        vals.insert({keys[i], to_GF2E(temp)});
        auto tempval = to_GF2E(temp);
//        cout<<"val in GF2E = "<<tempval<<endl;

        vector<byte> tempvec(fieldSizeBytes);
        BytesFromGF2X(tempvec.data(), rep(tempval), fieldSizeBytes);
//        for (int j=0; j<fieldSizeBytes; j++){
//            cout<<"returned val in bytes = "<<(int)*(tempvec.data() + j)<< " ";
//        }
//        cout<<endl;
    }

    first.clear();
    second.clear();

    variables.clear();
    variables.resize(2*tableRealSize + gamma, to_GF2E(0));
}

void initField(int fieldSize) {
    NTL::GF2X irreducible_poly;
    NTL::BuildIrred(irreducible_poly, fieldSize);  // 构造不可约多项式
    NTL::GF2EContext context(irreducible_poly);    // 创建GF(2^fieldSize)的域上下文
    context.restore();                      // 初始化该域
}

int solve_api(const GF2EMatrix & A, const GF2EVector & B, GF2EVector & X, int fieldSize) {

    // typedef LinBox::NTL_GF2E Field;
	// Field F(2, fieldSize);

	size_t rows = A.size();
	if(0 == rows) {
		return -__LINE__;
	}
	if(B.size() != rows) {
		return -__LINE__;
	}
	size_t cols = A[0].size();
	if(0 == cols) {
		return -__LINE__;
	}
	// SparseMatrix<Field> mA(F, rows, cols);
    GF2EMatrix augmentedMatrix(rows, GF2EVector(cols + 1));
	for(size_t i = 0; i < rows; ++i) {
		for(size_t j = 0; j < cols; ++j) {
			augmentedMatrix[i][j] = A[i][j];
		}
        augmentedMatrix[i][cols] = B[i];
	}

	 // 高斯消元法
     size_t rank = 0;
     size_t pivot = 0; // 当前处理的列
     for (size_t i = 0; i < rows && pivot < cols; ++i) {
         // 寻找主元
         size_t lead = i;
         while (lead < rows && augmentedMatrix[lead][pivot] == 0) {
             lead++;
         }
         if (lead >= rows) {
             // 当前列没有主元，跳过
             pivot++;
             if (pivot >= cols) break;
             i--; // 重新检查当前行
             continue;
         }
 
         // 交换行，将主元移到当前行
         swap(augmentedMatrix[i], augmentedMatrix[lead]);
 
         // 消去主元下方的元素
         for (size_t j = i + 1; j < rows; ++j) {
             if (augmentedMatrix[j][pivot] != 0) {
                 for (size_t k = pivot; k <= cols; ++k) {
                    augmentedMatrix[j][k] = augmentedMatrix[j][k] + augmentedMatrix[i][k];
                 }
             }
         }
 
         rank++;
         pivot++;
     }
 
     // 检查是否无解或有无穷解
     for (size_t i = rank; i < rows; ++i) {
         if (augmentedMatrix[i][cols] != 0) {
             // 方程无解
             return -__LINE__;
         }
     }
 
     // 回代求解
     X.resize(cols);
     for (size_t i = rank - 1; i < rows; --i) {
         size_t pivotCol = -1;
         for (size_t j = 0; j < cols; ++j) {
             if (augmentedMatrix[i][j] != 0) {
                 pivotCol = j;
                 break;
             }
         }
         if (pivotCol == -1) continue;
 
         NTL::GF2E sum = augmentedMatrix[i][cols];
         for (size_t j = pivotCol + 1; j < cols; ++j) {
            sum = sum + (augmentedMatrix[i][j] * X[j]); 
         }
         X[pivotCol] = sum;
     }
 
     return 0;
}

// int solve_api(NTL::mat_GF2E& A, NTL::vec_GF2E& B, NTL::vec_GF2E& X, int fieldSize){
//     NTL::GF2X irreducible_poly;
//     NTL::BuildIrred(irreducible_poly, fieldSize);  // 构造不可约多项式
//     NTL::GF2EContext context(irreducible_poly);    // 创建GF(2^fieldSize)的域上下文
//     context.restore();                      // 初始化该域

//     // 检查输入合法性
//     long rows = A.NumRows();
//     if (rows == 0) return -__LINE__;
//     long cols = A.NumCols();
//     if (cols == 0 || rows != cols) return -__LINE__;  // 必须为方阵
//     if (B.length() != rows) return -__LINE__;

//     // 构造矩阵 A 和向量 B（直接使用 NTL 的 mat_GF2E/vec_GF2E 类型）
//     mat_GF2E& mA = A;  // 确保类型一致
//     vec_GF2E& vB = B;  // 确保类型一致

//     // 检查矩阵是否可逆
//     GF2E det;
//     determinant(det, mA);                     // 计算行列式
//     if (IsZero(det)) return -__LINE__;        // 矩阵不可逆

//     // 求解线性方程组 AX = B
    
//     solve(det, X, mA, vB);                         // 直接传递引用（关键修正）
//     return 0;
// }



std::vector<unsigned char> generateKey(int keySizeBits) {
    int keySizeBytes = keySizeBits / 8;
    std::vector<unsigned char> key(keySizeBytes);
    
    if (RAND_bytes(key.data(), keySizeBytes) != 1) {
        throw std::runtime_error("Failed to generate secure key");
    }
    return key;
}

ObliviousDictionary::ObliviousDictionary(int hashSize, int fieldSize, int gamma) : hashSize(hashSize), fieldSize(fieldSize), gamma(gamma){

    initField(fieldSize);
    fieldSizeBytes = fieldSize % 8 == 0 ? fieldSize/8 : fieldSize/8 + 1;

    auto start1 = high_resolution_clock::now();
    auto key = generateKey(128);
    auto start2 = high_resolution_clock::now();
    auto keygenerate_time = duration_cast<milliseconds>(start2 - start1);
    // cout<<"密钥生成时间: "<<keygenerate_time.count()<<"ms"<<endl;

    // cout << "密钥（十六进制）: ";
    // for (unsigned char byte : key) {
    //     cout << hex << setfill('0') << setw(2) << static_cast<int>(byte);
    // }
    // cout << endl;
    // prg.setKey(key);


    //the values are fixed for tests reasons
    firstSeed = 1;
    secondSeed = 2;
    dhSeed = 3;

    DH = Hasher(dhSeed);

    auto start = high_resolution_clock::now();
    createSets();
    auto end = high_resolution_clock::now();
    auto duration = duration_cast<milliseconds>(end-start).count();

//    cout << "time in milliseconds for create sets: " << duration << endl;

//    firstEncValues.resize(tableRealSize, 0);
//    secondEncValues.resize(tableRealSize, 0);
    variables.resize(2*tableRealSize + gamma, to_GF2E(0));
   
    cout<<"variables.size = "<<variables.size()<<endl;
    sign.resize(2*tableRealSize, 0);
//    keys.resize(hashSize);
//    vals.reserve(hashSize);
//
//    for (int i=0; i<hashSize; i++){
//        keys[i] = prg.getRandom64() >> 3;
//        vals.insert({keys[i],prg.getRandom64()>>3});
//    }
//
//    int numKeysToCheck = 10;
//    cout<<"keys to check with the other party"<<endl;
//    for (int i=0; i<numKeysToCheck; i++){
//        cout<<"key = "<<keys[i]<<" val = "<<vals[keys[i]]<<endl;
//    }



}

void ObliviousDictionary::fillTables(){

    #pragma omp parallel for schedule(static)
    for (int i=0; i<hashSize; i++){
        #pragma omp critical(first_insert)
        first.insert({keys[i]});
        #pragma omp critical(second_insert)
        second.insert({keys[i]});

    }

}


void ObliviousDictionary::peeling(){

    //新加+修改
    // peelingVector.resize(hashSize);
    peelingVector.clear();
    peelingVector.reserve(hashSize);

    peelingCounter = 0;

    
    //Goes on the first hash
    for (int position = 0; position<tableRealSize; position++){
        const auto sz = first.bucket_size(position);
        if (sz == 1){
            //Delete the vertex from the graph
            auto key = *first.begin(position);
//                cout<<"remove key "<<key<<endl;
            peelingVector[peelingCounter++] = key;
            first.erase(key);

            //Update the second vertex on the edge
            second.erase(key);
        }
    }
    

//    cout << "time in milliseconds for first loop: " << duration << endl;

    
    //goes on the second hash
    for (int position = 0; position<tableRealSize; position++){
        if (second.bucket_size(position) == 1){
            //Delete the vertex from the graph
            auto key = *second.begin(position);
//                peelingVector.push_back(key);
//                cout<<"remove key "<<key<<endl;
//                second.erase(key);

            int secondBucket = 0;

            while(secondBucket <= position) {

                peelingVector[peelingCounter++] = key;
//                    cout<<"remove key "<<key<<endl;
                second.erase(key);

//                    if (secondBucket>0) cout<<"loop in peeling"<<endl;
                //Update the second vertex on the edge
                int bucket = first.bucket(key);
                first.erase(key);
                if (first.bucket_size(bucket) == 1) {
                    key = *first.begin(bucket);
//                        cout<<"remove key from first "<<key<<endl;
                    peelingVector[peelingCounter++] = key;
                    first.erase(key);

                    //Update the second vertex on the edge
                    secondBucket = second.bucket(key);
                    second.erase(key);
                    if (second.bucket_size(secondBucket) == 1) {
                        key = *second.begin(secondBucket);
//                            peelingVector.push_back(key);
//                            cout<<"remove key "<<key<<endl;
//                            second.erase(key);
                    } else {
                        secondBucket = position + 1;
                    }
                } else {
                    secondBucket = position + 1;
                }

            }
        }
    }
    

//    cout << "time in milliseconds for second loop: " << duration << endl;
//
//    if (hasLoop()){
//        cout << "remain loops!!!" << endl;
//    }

//    cout<<"peelingCounter = "<<peelingCounter<<endl;

}



//新增+修改
// void ObliviousDictionary::generateExternalToolValues(){

// //    int matrixSize = first.size()*(2*tableRealSize+gamma); // the rows count is the number of edges left after peeling
//                                                         //columns count is number of vertexes and gamma bits.

// //    byte* matrix = new byte(matrixSize);
// //    memset(matrix, 0, matrixSize);
// //    byte* values = new byte(first.size());
// //    auto start = high_resolution_clock::now();
//     int matrixSize = hashSize - peelingCounter;
   
//     GF2EMatrix matrix(matrixSize); 
    

// //    cout<<"num of cols = "<<2*matrixSize + gamma<<endl;
// //    for(size_t i = 0; i < matrixSize; ++i) {
// //        matrix[i].resize(2*tableRealSize+gamma);
// //        for(size_t j = 0; j < 2*tableRealSize+gamma; ++j) {
// //            matrix[i][j] = to_GF2E(0);
// //        }
// //    }
//     GF2EVector values(matrixSize);

// //    auto end = high_resolution_clock::now();
// //    auto duration = duration_cast<milliseconds>(end-start).count();

// //    cout << "construct time in milliseconds for protocol: " << duration << endl;

//     unordered_map<uint64_t, int> firstTableCols;
//     unordered_map<uint64_t, int> secondTableCols;
// //    cout<<"matrix:"<<endl;
// //    for (int i=0; i<first.size(); i++){
// //        for (int j=0; j<2*tableRealSize+gamma; j++){
// //            cout<<matrix[i][j]<<" ";
// //        }
// //        cout<<endl;
// //    }
// //    GF2X irreduciblePolynomial = BuildSparseIrred_GF2X(132);
// //    GF2E::init(irreduciblePolynomial);
//     //Get all the edges that are in the graph's circles and calc the polynomial values that should be for them.

// //    start = high_resolution_clock::now();
//     int rowCounter = 0;
//     int firstColsCounter = 0;
//     int secondColsCounter = 0;

//     int firstPos, secondPos;
//     for (int i=0; i<tableRealSize; i++){
//         if (first.bucket_size(i) > 1){
//             for (auto key = first.begin(i); key!= first.end(i); ++key){

//                 matrix[rowCounter].resize(2*matrixSize+gamma);
// //                matrix[edgesCounter*(2*tableRealSize+60) + i] = 1; //put 1 in the left vertex of the edge
// //                matrix[edgesCounter*(2*tableRealSize+60) + tableRealSize + second.bucket(*key)] = 1; //put 1 in the right vertex of the edge

//                 if (firstTableCols.find(i) == firstTableCols.end()){
//                     firstTableCols.insert({i, firstColsCounter});
//                     firstColsCounter++;
//                 }

//                 int secondIndex = second.bucket(*key);
//                 if (secondTableCols.find(secondIndex) == secondTableCols.end()){
//                     secondTableCols.insert({secondIndex, secondColsCounter});
//                     secondColsCounter++;

//                 }
//                 firstPos = firstTableCols[i];
//                 secondPos = secondTableCols[secondIndex];
// //                cout<<"key "<<*key<<" first hash val = "<<i<< "and index "<<firstTableCols[i]<<" in the first cols"<<endl;
// //                cout<<"key "<<*key<<" second hash val = "<<secondIndex<<"and index "<<secondTableCols[secondIndex]<<" in the second cols"<<endl;


//                 matrix[rowCounter][firstPos] = to_GF2E(1); //put 1 in the left vertex of the edge
//                 matrix[rowCounter][matrixSize + secondPos] = to_GF2E(1); //put 1 in the right vertex of the edge
//                 sign[i] = 1;
//                 sign[tableRealSize + secondIndex] = 1;
//                 auto dhBits = getDHBits(*key);
// //                cout<<"DH bits: "<<dhBits<<endl;
//                 uint64_t mask = 1;
//                 for (int j=0; j<gamma; j++){
// //                    matrix[edgesCounter*(2*tableRealSize+60) + 2*tableRealSize + j] = dhBIts & mask; //put 1 in the right vertex of the edge
// //                    cout<<(dhBits & mask)<<" ";
//                     matrix[rowCounter][ 2*matrixSize + j] = to_GF2E(dhBits & mask); //put 1 in the right vertex of the edge
// //                    matrix[edgesCounter][ 2*tableRealSize + j] = to_GF2E(1); //put 1 in the right vertex of the edge
//                     dhBits = dhBits >> 1;

//                 }
// //                cout<<endl;
//                 values[rowCounter] = vals[*key];
//                 rowCounter++;

//             }
//         }
//     }

// //     end = high_resolution_clock::now();
// //     duration = duration_cast<milliseconds>(end-start).count();

// //    cout << "fill time in milliseconds for protocol: " << duration << endl;

// //    cout<<"matrix:"<<endl;
// //    for (int i=0; i<rowCounter; i++){
// //        for (int j=0; j<2*rowCounter+gamma; j++){
// //            cout<<matrix[i][j]<<" ";
// //        }
// //        cout<<endl;
// //    }

//     // cout<<"num of equations =  "<<rowCounter<<endl;

//     auto start = high_resolution_clock::now();

//     GF2EVector variablesSlim(2*matrixSize + gamma);
//     //call the solver and get the results in variables
//     solve_api(matrix, values, variablesSlim, fieldSize);

//     auto end = high_resolution_clock::now();
//     auto duration = duration_cast<milliseconds>(end-start).count();

//     // cout << "solver time in milliseconds for protocol: " << duration << endl;
//     for (int i=0; i<tableRealSize; i++) {
//         if (first.bucket_size(i) > 1) {
//             for (auto key = first.begin(i); key != first.end(i); ++key) {
// //                matrix[edgesCounter*(2*tableRealSize+60) + i] = 1; //put 1 in the left vertex of the edge
// //                matrix[edgesCounter*(2*tableRealSize+60) + tableRealSize + second.bucket(*key)] = 1; //put 1 in the right vertex of the edge

//                 int secondIndex = second.bucket(*key);
//                 variables[i] = variablesSlim[firstTableCols[i]];
//                 variables[tableRealSize + secondIndex] = variablesSlim[matrixSize + secondTableCols[secondIndex]];
// //                auto val = variables[i] + variables[tableRealSize + second.bucket(*key)] ;
// //                auto dhBits = getDHBits(*key);
// //                uint64_t mask = 1;
// //                for (int j=0; j<gamma; j++){
// ////                    matrix[edgesCounter*(2*tableRealSize+60) + 2*tableRealSize + j] = dhBIts & mask; //put 1 in the right vertex of the edge
// //                    if (dhBits & mask)
// //                        val +=variables[ 2*tableRealSize + j];
// //                    dhBits = dhBits >> 1;
// //
// //                }
// //
// //                if (val != vals[*key]){
// //                    cout<<"wrong value!!"<<endl;
// //                } else{
// //                    cout<<"correct!!"<<endl;
// //                }
// //                edgesCounter++;

//             }
//         }
//     }

//     for (int i=0; i<gamma; i++){
//         variables[2*tableRealSize + i] = variablesSlim[2*matrixSize + i];
//     }


// // //    cout<<"variables:"<<endl;
// //    for (int i=0; i<variables.size(); i++){
// //        cout<<"variable["<<i<<"] = "<<variables[i]<<endl;
// //    }
   

// }

void ObliviousDictionary::generateExternalToolValues() {
    // 1. 计算行数与列数
    int rowCount = hashSize - peelingCounter;
    int colCountA = 0, colCountB = 0;
    int featureCols = 2 * rowCount + gamma;

    // 2. 预分配矩阵和向量，避免 resize+memset
    GF2EMatrix matrix(rowCount);
    for (auto &row : matrix) {
        row.assign(featureCols, to_GF2E(0));
    }
    GF2EVector values(rowCount);

    // 3. 预估第一/第二哈希表可能的不同桶数，提前 reserve
    std::unordered_map<uint64_t,int> firstTableCols;
    firstTableCols.reserve(rowCount);
    std::unordered_map<uint64_t,int> secondTableCols;
    secondTableCols.reserve(rowCount);

    // 4. 主循环：只遍历有多余边的桶，减少桶扫描
    int rowCounter = 0;
    for (int posA = 0; posA < tableRealSize; ++posA) {
        auto szA = first.bucket_size(posA);
        if (szA <= 1) continue;  // 跳过度≤1的桶

        for (auto it = first.begin(posA), end = first.end(posA); it != end; ++it) {
            uint64_t key = *it;
            int posB = second.bucket(key);

            // 4.1 首次见到的桶，赋列索引
            auto itA = firstTableCols.find(posA);
            if (itA == firstTableCols.end()) {
                itA = firstTableCols.emplace(posA, colCountA++).first;
            }
            auto itB = secondTableCols.find(posB);
            if (itB == secondTableCols.end()) {
                itB = secondTableCols.emplace(posB, colCountB++).first;
            }

            int colA = itA->second;
            int colB = itB->second + rowCount;  // 右半区偏移 rowCount

            // 4.2 填 Matrix（左顶点、右顶点、DH bits）
            auto &row = matrix[rowCounter];
            row[colA] = to_GF2E(1);
            row[colB] = to_GF2E(1);

            uint64_t dhBits = getDHBits(key);
            int base = 2 * rowCount;
            for (int bit = 0; bit < gamma; ++bit) {
                // 依次写入 gamma 比特
                row[base + bit] = to_GF2E(dhBits & 1);
                dhBits >>= 1;
            }

            // 4.3 填值向量
            values[rowCounter] = vals[key];
            ++rowCounter;
        }
    }

    // 5. 调用求解器
    auto start = high_resolution_clock::now();
    GF2EVector variablesSlim(2 * rowCount + gamma);
    solve_api(matrix, values, variablesSlim, fieldSize);
    auto duration = duration_cast<milliseconds>(high_resolution_clock::now() - start).count();
    // cout << "solver time: " << duration << " ms\n";

    // 6. 从 slim 结果拷回到 variables
    //    先左、右顶点变量，再 gamma 位
    for (const auto &p : firstTableCols) {
        variables[p.first] = variablesSlim[p.second];
    }
    for (const auto &p : secondTableCols) {
        variables[tableRealSize + p.first] = variablesSlim[rowCount + p.second];
    }
    for (int bit = 0; bit < gamma; ++bit) {
        variables[2*tableRealSize + bit] = variablesSlim[2*rowCount + bit];
    }
}



void ObliviousDictionary::unpeeling(){
    uint64_t key;
    byte* randomVal;
    GF2E dhBitsVal;
    GF2X temp;
    int indicesSize;

    vector<int> indices(gamma+2);

    while (peelingCounter > 0){
        key = peelingVector[--peelingCounter];
        indicesSize = dec(key, indices);

        dhBitsVal = 0;
        for (int j=2; j<indicesSize; j++){

            dhBitsVal += variables[2*tableRealSize+ indices[j]]; //put 1 in the right vertex of the edge

        }

        if (variables[indices[0]] == 0 && variables[tableRealSize + indices[1]] == 0 && sign[indices[0]] == 0 && sign[tableRealSize + indices[1]] == 0){
            variables[indices[0]] = to_GF2E(temp);             
        }
        if (variables[indices[0]] == 0 && sign[indices[0]] == 0){
            variables[indices[0]] = vals[key] + variables[tableRealSize + indices[1]] + dhBitsVal;         
        } 
        if (variables[tableRealSize + indices[1]] == 0 && sign[tableRealSize + indices[1]] == 0){
            variables[tableRealSize + indices[1]] = vals[key] + variables[indices[0]] + dhBitsVal;
        }
    }
}



void ObliviousDictionary::checkOutput(){

    uint64_t key;
    GF2E val, dhBitsVal;
    vector<int> indices(gamma+2);
    int indicesSize;

    for (int i=0; i<hashSize; i++){
        key = keys[i];
        val = vals[key];

        indicesSize = dec(key, indices);

        dhBitsVal = 0;
        for (int j=2; j<indicesSize; j++){
            dhBitsVal += variables[2*tableRealSize+ indices[j]]; //put 1 in the right vertex of the edge

        }

        if ((variables[indices[0]] + variables[tableRealSize + indices[1]] + dhBitsVal) == val) {
            if (i%100000 == 0)
                cout<<"good value!!! val = "<<val<<endl;
        } else {//if (!hasLoop()){
            cout<<"invalid value :( val = "<<val<<" wrong val = "<<(variables[indices[0]] + variables[tableRealSize + indices[1]] + dhBitsVal)<<endl;
            cout<<"variables["<<indices[0]<<"] = "<<variables[indices[0]]<<endl;
            cout<<"variables["<<tableRealSize + indices[1]<<"] = "<<variables[tableRealSize + indices[1]]<<endl;
            cout<<"dhBitsVal = "<<dhBitsVal<<endl;
        }

    }
}

bool ObliviousDictionary::hasLoop(){
    for (int position = 0; position<tableRealSize; position++) {
        if (first.bucket_size(position) > 1) {
            return true;
        }
    }
    return false;
}

// int main(){
//     // ObliviousDictionary* dic;
//     // dic = new ObliviousDictionary(65536, 2, 60);
    
//     // delete dic;
//     cout<<"gaoruirui"<<"-----------------------------------"<<endl;
//     return 0;
// }