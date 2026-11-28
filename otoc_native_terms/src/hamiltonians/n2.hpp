#define N 2
#define Nop 1
#define Ncycles 0
std::bitset<N> P_matrix[Nop]={std::bitset<N>("11")};
std::bitset<Nop> cycles[1]={};
const int D0_size=3;
double D0_coeff[D0_size]={-0.225,-0.05,-0.05};
std::bitset<N> D0_product[D0_size]={std::bitset<N>("11"),std::bitset<N>("01"),std::bitset<N>("10")};
const int D_maxsize=2;
int D_size[Nop]={2};
double D_coeff[Nop][D_maxsize]={{-0.25,0.25}};
std::bitset<N> D_product[Nop][D_maxsize]={{std::bitset<N>("0"),std::bitset<N>("11")}};
#define PMR_HAS_PROJECTED_ZERO
#define PMR_HAS_ORDERED_BLOCKS
