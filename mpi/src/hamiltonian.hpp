#define N        4
#define Nop      1
#define Ncycles  0

std::bitset<N> P_matrix[Nop] = {std::bitset<N>("1111")};
std::bitset<Nop> cycles[Ncycles] = {};

const int D0_size = 11;
double D0_coeff[D0_size] = {-0.098864, 0.171198, 0.171198, -0.222786, -0.222786, 0.168622, 0.120545, 0.165867, 0.165867, 0.120545, 0.174348};
std::bitset<N> D0_product[D0_size] = {std::bitset<N>("0"), std::bitset<N>("1"), std::bitset<N>("10"), std::bitset<N>("100"), std::bitset<N>("1000"), std::bitset<N>("11"), std::bitset<N>("101"), std::bitset<N>("1001"), std::bitset<N>("110"), std::bitset<N>("1010"), std::bitset<N>("1100")};

const int D_maxsize = 4;
int D_size[Nop] = {4};
double D_coeff[Nop][D_maxsize] = {{0.0453222, -0.0453222, -0.0453222, 0.0453222}};
std::bitset<N> D_product[Nop][D_maxsize] = {{std::bitset<N>("1100"), std::bitset<N>("110"), std::bitset<N>("1001"), std::bitset<N>("11")}};
