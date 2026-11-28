#define N        4
#define Nop      4
#define Ncycles  1

std::bitset<N> P_matrix[Nop] = {std::bitset<N>("0011"), std::bitset<N>("0110"), std::bitset<N>("1001"), std::bitset<N>("1100")};
std::bitset<Nop> cycles[Ncycles] = {std::bitset<Nop>("1111")};

const int D0_size = 4;
double D0_coeff[D0_size] = {0.25, 0.25, 0.25, 0.25};
std::bitset<N> D0_product[D0_size] = {std::bitset<N>("11"), std::bitset<N>("110"), std::bitset<N>("1100"), std::bitset<N>("1001")};

const int D_maxsize = 2;
int D_size[Nop] = {2, 2, 2, 2};
double D_coeff[Nop][D_maxsize] = {{-0.5, 0.5}, {-0.5, 0.5}, {-0.5, 0.5}, {-0.5, 0.5}};
std::bitset<N> D_product[Nop][D_maxsize] = {{std::bitset<N>("0"), std::bitset<N>("11")}, {std::bitset<N>("0"), std::bitset<N>("110")}, {std::bitset<N>("110"), std::bitset<N>("1111")}, {std::bitset<N>("0"), std::bitset<N>("1100")}};
