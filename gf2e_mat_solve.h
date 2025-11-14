#include <vector>
#include <NTL/GF2E.h>

typedef std::vector< NTL::GF2E > GF2EVector;
typedef std::vector< GF2EVector > GF2EMatrix;

// typedef NTL::vec_GF2E GF2EVector;       // 替换为NTL原生向量类型
// typedef NTL::mat_GF2E GF2EMatrix;       // 替换为NTL原生矩阵类型

void initField(int fieldSize);
int solve_api(const GF2EMatrix & A, const GF2EVector & B, GF2EVector & X, int fieldSize);
