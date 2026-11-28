#define N 4
#define Nop 3
#define Ncycles 0
std::bitset<N> P_matrix[Nop]={std::bitset<N>("0011"),std::bitset<N>("0110"),std::bitset<N>("1100")};
std::bitset<Nop> cycles[1]={};
const int D0_size=7;
double D0_coeff[D0_size]={-0.225,-0.225,-0.225,-0.05,-0.05,-0.05,-0.05};
std::bitset<N> D0_product[D0_size]={std::bitset<N>("0011"),std::bitset<N>("0110"),std::bitset<N>("1100"),std::bitset<N>("0001"),std::bitset<N>("0010"),std::bitset<N>("0100"),std::bitset<N>("1000")};
const int D_maxsize=2;
int D_size[Nop]={2,2,2};
double D_coeff[Nop][D_maxsize]={{-0.25,0.25},{-0.25,0.25},{-0.25,0.25}};
std::bitset<N> D_product[Nop][D_maxsize]={{std::bitset<N>("0"),std::bitset<N>("0011")},{std::bitset<N>("0"),std::bitset<N>("0110")},{std::bitset<N>("0"),std::bitset<N>("1100")}};
#define PMR_HAS_PROJECTED_ZERO
#define PMR_HAS_ORDERED_BLOCKS

