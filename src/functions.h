#pragma once

#include <climits>
#include <array>
#include <sstream>
#include <fstream>
template <typename T>
constexpr T VALUE_MIN() { return std::numeric_limits<T>::lowest(); }

#define SINGLE_MAX_LEN 20
#define MIN_STACKPAIR_GAP 5
#define MIN_MULTI_GAP 10
#define NOTON 16 // NUM_OF_TYPE_OF_NUCS
#define HAIRPIN_GAP 3 // NUM_OF_SMALLEST_DIS_CAN_PAIR

//Amino acids label
#define normal_ami -1
#define Arg 0
#define Leu 1
#define Ser 2

#define base_number 16
#define square_base_number 256
#define cube_base_number 4096
#define fourthPower_base_number 65536

#define MIN2(A, B) ((A) < (B) ? (A) : (B))
#define MAX2(A, B) ((A) > (B) ? (A) : (B))

//global variables
double LDCONST = 100;
double lambda;
double crosspair_penalty;
int num_threads = 0;              // 0: serial exact DP, >0: pthread exact DP with this many threads
bool pthread_full_export = false; // pthread exact DP: copy all states back to AllTables (circular modes)
bool pt_stat = false;             // -pstat: time the phases / threads / anti-diagonals of the pthread DP
std::string pt_diag_file;         // -pdiag <file>: per-anti-diagonal timings (CSV), implies -pstat
int pt_sched = 0;                 // -psched dynamic|static
int pt_chunk = 0;                 // -pchunk <n>: chunk size of the dynamic schedule (0: automatic)
int pt_pin = 0;                   // -pin 0|1|2: pin threads (1: one per core first, 2: SMT siblings first)
double MFE_scalar;
double CAI_scalar;
int beamsize;
bool pareto;
bool is_beam_speedup;


bool _allowed_pairs[NOTON][NOTON];
bool xcon_table[3][2][NOTON][NOTON];
// std::unordered_map<char, std::unordered_map<int,int>> CodonSetCAIMap;
std::unordered_map<char, std::unordered_map<int, double>> CodonSetCAIMap;
std::unordered_map<char, std::unordered_map<int, double>> CodonSetCAIMap_LD;
std::unordered_map<char, std::unordered_map<int, double>> CodonSetCAIMap_DN;
// std::unordered_map<std::string, int> CalCAIMap; //for get weighted CAI score from codon string
std::unordered_map<std::string, double> CalCAIMap;
std::unordered_map<std::string, double> CalCAIMap_DN;
std::unordered_map<std::string, double> unweighted_CAIMap;
std::vector<std::array<std::array<uint8_t, 16>, 16>> IsLegal_temp;
std::unordered_map<int, std::string> sp_backtrack;
std::unordered_map<std::string, float> cai_table_csv;
// declaration of functions
int BASE(const std::string& x);
std::string reCodon(std::string acid_label, int last_codon);
double getScoreByCodon(std::string acid_label, std::string codon, bool is_DN);

std::unordered_map<std::string, std::string>  Amino_label = {
        {"A","GCN"},{"C","UGY"},{"D","GAY"},{"E","GAR"},{"F","UUY"},
        {"G","GGN"},{"H","CAY"},{"I","AUH"},{"K","AAR"},{"L","YVn"},
        {"M","AUG"},{"N","AAY"},{"P","CCN"},{"Q","CAR"},{"R","MOn"},
        {"S","WSz"},{"T","ACN"},{"V","GUN"},{"W","UGG"},{"Y","UAY"},
        {"*","NNN"}
    };

std::unordered_map<char, std::vector<std::string>>  Amino_to_nucs = {
    {'A',{"GCU","GCC","GCA","GCG"}},
    {'R',{"CGU","CGC","CGA","CGG","AGA","AGG"}},
    {'N',{"AAU","AAC"}},
    {'D',{"GAU","GAC"}},
    {'C',{"UGU","UGC"}},
    {'Q',{"CAA","CAG"}},
    {'E',{"GAA","GAG"}},
    {'G',{"GGU","GGC","GGA","GGG"}},
    {'H',{"CAU","CAC"}},
    {'M',{"AUG"}},
    {'I',{"AUU","AUC","AUA"}},
    {'L',{"CUU","CUC","CUA","CUG","UUA","UUG"}},
    {'K',{"AAA","AAG"}},
    {'F',{"UUU","UUC"}},
    {'P',{"CCU","CCC","CCA","CCG"}},
    {'S',{"UCU","UCC","UCA","UCG","AGU","AGC"}},
    {'T',{"ACU","ACC","ACA","ACG"}},
    {'W',{"UGG"}},
    {'Y',{"UAU","UAC"}},
    {'V',{"GUU","GUC","GUA","GUG"}},
};

std::vector<std::vector<std::string>> CodonSet=
{
    {"A","GCU"},{"A","GCC"},{"A","GCA"},{"A","GCG"},
    {"R","CGU"},{"R","CGC"},{"R","CGA"},{"R","CGG"},{"R","AGA"},{"R","AGG"},
    {"N","AAU"},{"N","AAC"},
    {"D","GAU"},{"D","GAC"},
    {"C","UGU"},{"C","UGC"},
    {"Q","CAA"},{"Q","CAG"},
    {"E","GAA"},{"E","GAG"},
    {"G","GGU"},{"G","GGC"},{"G","GGA"},{"G","GGG"},
    {"H","CAU"},{"H","CAC"},
    {"M","AUG"},
    {"I","AUU"},{"I","AUC"},{"I","AUA"},
    {"L","CUU"},{"L","CUC"},{"L","CUA"},{"L","CUG"},{"L","UUA"},{"L","UUG"},
    {"K","AAA"},{"K","AAG"},
    {"F","UUU"},{"F","UUC"},
    {"P","CCU"},{"P","CCC"},{"P","CCA"},{"P","CCG"},
    {"S","UCU"},{"S","UCC"},{"S","UCA"},{"S","UCG"},{"S","AGU"},{"S","AGC"},
    {"T","ACU"},{"T","ACC"},{"T","ACA"},{"T","ACG"},
    {"W","UGG"},
    {"Y","UAU"},{"Y","UAC"},
    {"V","GUU"},{"V","GUC"},{"V","GUA"},{"V","GUG"},
};

// 給定 氨基酸, codon(AUCG only) 回傳該 codon 分數
double getScoreByCodon(std::string acid_label, std::string codon, bool is_DN){
    static const std::unordered_map<std::string, int> baseMap = {
        {"A", 1},
        {"C", 2},
        {"G", 3},
        {"U", 4},
        {"G_AG1", 5},
        {"G_AG2", 6},
        {"U_AG1", 7},
        {"U_AG2", 8},
        {"A1", 9},
        {"A2", 10},
        {"G1", 11},
        {"G2", 12},
        {"G_CU", 13},
        {"U1", 14},
        {"C1", 15}
    };

    for (const auto& [acid_label, sub_map] : (is_DN ? CodonSetCAIMap_DN : CodonSetCAIMap)) {
        if(acid_label == 'L') {
            if(codon[2] == 'A' || codon[2] == 'G'){
                return sub_map.at(baseMap.at(std::string(1, codon[2]) + (codon[0]=='A'?"1":"2")) );
            } else {
                return sub_map.at(baseMap.at(std::string(1, codon[2])));
            }
        } else if (acid_label == 'S') {
            return sub_map.at(baseMap.at(std::string(1, codon[2]) + (codon[0]=='A'?"1":"")));
        } else if (acid_label == 'R') {
            if(codon[2] == 'A' || codon[2] == 'G'){
                return sub_map.at(baseMap.at(std::string(1, codon[2]) + (codon[0]=='A'?"1":"2")));
            } else {
                return sub_map.at(baseMap.at(std::string(1, codon[2])));
            }
        } else {
            return sub_map.at(baseMap.at(std::string(1, codon[2])));
        } 
    }
    return INT_MIN;
}

std::string reCodon(std::string acid_label, int last_codon){
    static const std::unordered_map<int, std::string> baseMap = {
        {1, "A"},
        {2, "C"},
        {3, "G"},
        {4, "U"},
        {5, "G_AG1"},
        {6, "G_AG2"},
        {7, "U_AG1"},
        {8, "U_AG2"},
        {9, "A1"},
        {10, "A2"},
        {11, "G1"},
        {12, "G2"},
        {13, "G_CU"},
        {14, "U1"},
        {15, "C1"}
    };

    std::string last_codon_type = baseMap.at(last_codon);
    if (acid_label == "S") {
        if (last_codon_type == "C1" || last_codon_type == "U1") {
            return "AG" + std::string(1, last_codon_type[0]);
        } else {
            return "UC" + std::string(1, last_codon_type[0]);
        }
    } else if (acid_label == "L") {
        if (last_codon_type == "A1" || last_codon_type == "G1") {
            return "AU" + std::string(1, last_codon_type[0]);
        } else {
            return "CU" + std::string(1, last_codon_type[0]);
        }
    } else if (acid_label == "R") {
        if (last_codon_type == "A1" || last_codon_type == "G1") {
            return "AG" + std::string(1, last_codon_type[0]);
        } else {
            return "CG" + std::string(1, last_codon_type[0]);
        }
    } else {
        for(auto codon : Amino_to_nucs[last_codon_type[0]]) {
            if(codon[2] == last_codon_type[0]){
                return codon;
            }
        }
    }
    return "";
}

std::unordered_map<std::string,int> sp_loops = {
    {"CAACG",680},{"GUUAC",690},
    {"CAACGG",550},{"CCAAGG",330},{"CCACGG",370},{"CCCAGG",340},{"CCGAGG",350},{"CCGCGG",360},{"CCUAGG",370},
    {"CCUCGG",250},{"CUAAGG",360},{"CUACGG",280},{"CUCAGG",370},{"CUCCGG",270},{"CUGCGG",280},{"CUUAGG",350},
    {"CUUCGG",370},{"CUUUGG",370},
    {"ACAGUACU",280},{"ACAGUGAU",360},{"ACAGUGCU",290},{"ACAGUGUU",180}
};

std::vector<std::string> sp_loops_vec = {
    "CAACG","GUUAC",
    "CAACGG","CCAAGG","CCACGG","CCCAGG","CCGAGG","CCGCGG","CCUAGG","CCUCGG",
    "CUAAGG","CUACGG","CUCAGG","CUCCGG","CUGCGG","CUUAGG","CUUCGG","CUUUGG",
    "ACAGUACU","ACAGUGAU","ACAGUGCU","ACAGUGUU"
};

std::unordered_map<std::string, std::string>  re_Amino_label = 
{
    {"GCU","A"}, {"GCC","A"}, {"GCA","A"}, {"GCG","A"},
    {"CGU","R"}, {"CGC","R"}, {"CGA","R"}, {"CGG","R"}, {"AGA","R"}, {"AGG","R"},
    {"AAU","N"}, {"AAC","N"},
    {"GAU","D"}, {"GAC","D"},
    {"UGU","C"}, {"UGC","C"},
    {"CAA","Q"}, {"CAG","Q"},
    {"GAA","E"}, {"GAG","E"},
    {"GGU","G"}, {"GGC","G"}, {"GGA","G"}, {"GGG","G"},
    {"CAU","H"}, {"CAC","H"},
    {"AUU","I"}, {"AUC","I"}, {"AUA","I"},
    {"CUU","L"}, {"CUC","L"}, {"CUA","L"}, {"CUG","L"}, {"UUA","L"}, {"UUG","L"},
    {"AAA","K"}, {"AAG","K"},
    {"AUG","M"},
    {"UUU","F"}, {"UUC","F"},
    {"CCU","P"}, {"CCC","P"}, {"CCA","P"}, {"CCG","P"},
    {"UCU","S"}, {"UCC","S"}, {"UCA","S"}, {"UCG","S"}, {"AGU","S"}, {"AGC","S"},
    {"ACU","T"}, {"ACC","T"}, {"ACA","T"}, {"ACG","T"},
    {"UGG","W"},
    {"UAU","Y"}, {"UAC","Y"},
    {"GUU","V"}, {"GUC","V"}, {"GUA","V"}, {"GUG","V"}

};

std::unordered_map<char, std::vector<int>> Base_table={
    {'N',{BASE("A"),BASE("C"),BASE("G"),BASE("U")}},
    {'z',{BASE("A"),BASE("C"),BASE("G"),BASE("U"),BASE("U1"),BASE("C1")}},
    {'n',{BASE("A1"),BASE("G1"),BASE("A2"),BASE("G2"),BASE("C"),BASE("U")}},
    {'A',{BASE("A")}},
    {'U',{BASE("U")}},
    {'G',{BASE("G")}},
    {'C',{BASE("C")}},
    {'W',{BASE("A"),BASE("U")}},
    {'S',{BASE("G"),BASE("C")}},
    {'M',{BASE("A"),BASE("C")}},
    {'R',{BASE("A"),BASE("G")}},
    {'Y',{BASE("C"),BASE("U")}},
    {'H',{BASE("A"),BASE("C"),BASE("U")}},
    {'V',{BASE("U1"),BASE("U_AG2"),BASE("U_AG1")}},
    {'O',{BASE("G_CU"),BASE("G_AG2"),BASE("G_AG1")}}
};

class InputParser{
    public:
        InputParser (int &argc, char **argv){
            for (int i=1; i < argc; ++i)
                this->tokens.push_back(std::string(argv[i]));
        }

        std::string getCmdOption(const std::string &option) const{
            std::vector<std::string>::const_iterator itr;
            itr =  std::find(this->tokens.begin(), this->tokens.end(), option);
            if (itr != this->tokens.end() && ++itr != this->tokens.end()){
                return *itr;
            }
            return "";
        }

        bool cmdOptionExists(const std::string &option) const{
            return std::find(this->tokens.begin(), this->tokens.end(), option)
                   != this->tokens.end();
        }
    private:
        std::vector <std::string> tokens;
};

bool FindOption(int &argc, char **argv, std::string option){
    for (int i=1; i < argc; ++i){
        if(std::string(argv[i]) == option)
            return true;
    }
    return false;
}

void update_scalar(bool is_DN) {
    if (is_DN) {
        MFE_scalar = lambda;
        CAI_scalar = 1.0 - lambda;
    } else {
        MFE_scalar = 1.0;
        CAI_scalar = LDCONST * lambda;
    }
}

void PrintHelp() {
    std::cout
          << "USAGE:\n"
          << "  LinearCDSfold [OPTIONS] <SEQUENCE_FILE>\n"
          << "\n"
          << "ARGUMENTS:\n"
          << "  <SEQUENCE_FILE>           Amino acid sequence in FASTA format\n"
          << "\n"
          << "OPTIONS:\n"
          << "  -c <CODON_USAGE_FILE>     Codon usage frequency table\n"
          << "  -O <OBJECTIVE_FUNCTION>   Objective function for MFE and CAI\n"
          << "  -l <LAMBDA>               Scaling weight between MFE and CAI\n"
          << "  -m <SEARCH_MODE>, --mode <SEARCH_MODE>\n"
          << "                            Search strategy:\n"
          << "                              exact   – Exact search (default)\n"
          << "                              beam    – Beam search\n"
          << "                              pareto  – Pareto-optimal search using DERNA objective\n"
          << "  -b <BEAM_SIZE>            Beam size for beam search\n"
          << "  -p <THREADS>              Number of threads for the pthread exact search\n"
          << "                            (exact and pareto modes; default: serial code)\n"
          << "  -t <TAU1>, --tau1 <TAU1>  Termination threshold for Pareto-optimal search\n"
          << "  -u <TAU2>, --tau2 <TAU2>  Secondary threshold for Pareto-optimal search\n"
          << "  -o <FILE_NAME>            Output file for detailed results\n"
          << "  -f <FILE_NAME>            Output file for MFE/CAI results\n";
}

enum Manner {
    NONE = 0,
    MANNER_NONEtoN,
    MANNER_NONEtoF,
    MANNER_NONEtoS,
    MANNER_N_EtoN,
    MANNER_NtoC,
    MANNER_S_HP,
    MANNER_S_EtoS,
    MANNER_CtoM1,
    MANNER_M1_CtoM2,
    MANNER_M1_EtoM1,
    MANNER_M2toM1,
    MANNER_M2toMulti,
    MANNER_S_M2toMulti,
    MANNER_Multi_EtoMulti,
    MANNER_MultitoC,
    MANNER_F_EtoF,
    MANNER_CtoF,
    MANNER_F_CtoF,
    MANNER_C_StoCS,
    MANNER_S_CStoC,
    MANNER_S_C_StoC,
    MANNER_CStoC,
    MANNER_C_StoC,
    MANNER_CtoC,
    MANNER_S_CtoC,
    // sparse structure
    MANNER_S_S_F,
    MANNER_N_N_F,
    MANNER_C_H,
    MANNER_C_I,
    MANNER_C_M2,
    MANNER_M2_M2_F,
    MANNER_M2_M1_M1,
    MANNER_M2_F_M2,
    MANNER_M1_M2,
    MANNER_M1_M1_F,
    MANNER_M1_F_M1,
    MANNER_M1_C,
    MANNER_F_C,
    MANNER_F_F_F,
    MANNER_F_F_C
    // MANNER_S_HP
};

std::string mannerToString(Manner manner) {
    switch (manner) {
        case NONE:
            return "NONE";
        case MANNER_NONEtoN:
            return "MANNER_NONEtoN";
        case MANNER_NONEtoF:
            return "MANNER_NONEtoF";
        case MANNER_NONEtoS:
            return "MANNER_NONEtoS";
        case MANNER_N_EtoN:
            return "MANNER_N_EtoN";
        case MANNER_NtoC:
            return "MANNER_NtoC";
        case MANNER_S_HP:
            return "MANNER_S_HP";
        case MANNER_S_EtoS:
            return "MANNER_S_EtoS";
        case MANNER_CtoC:
            return "MANNER_CtoC";
        case MANNER_S_CtoC:
            return "MANNER_S_CtoC";
        case MANNER_CtoM1:
            return "MANNER_CtoM1";
        case MANNER_M1_CtoM2:
            return "MANNER_M1_CtoM2";
        case MANNER_M1_EtoM1:
            return "MANNER_M1_EtoM1";
        case MANNER_M2toM1:
            return "MANNER_M2toM1";
        case MANNER_M2toMulti:
            return "MANNER_M2toMulti";
        case MANNER_S_M2toMulti:
            return "MANNER_S_M2toMulti";
        case MANNER_Multi_EtoMulti:
            return "MANNER_Multi_EtoMulti";
        case MANNER_MultitoC:
            return "MANNER_MultitoC";
        case MANNER_F_EtoF:
            return "MANNER_F_EtoF";
        case MANNER_CtoF:
            return "MANNER_CtoF";
        case MANNER_F_CtoF:
            return "MANNER_F_CtoF";
        case MANNER_CStoC:
            return "MANNER_CStoC";
        case MANNER_C_StoC:
            return "MANNER_C_StoC";
        case MANNER_S_CStoC:
            return "MANNER_S_CStoC";
        case MANNER_S_C_StoC:
            return "MANNER_S_C_StoC";
        case MANNER_C_StoCS:
            return "MANNER_C_StoCS";
        // sparse loop use
        case MANNER_N_N_F:
            return "MANNER_N_N_F";
        case MANNER_S_S_F:
            return "MANNER_S_S_F";
        case MANNER_C_H:
            return "MANNER_C_H";
        case MANNER_C_I:
            return "MANNER_C_I";
        case MANNER_C_M2:
            return "MANNER_C_M2";
        case MANNER_M2_M2_F:
            return "MANNER_M2_M2_F";
        case MANNER_M2_M1_M1:
            return "MANNER_M2_M1_M1";
        case MANNER_M2_F_M2:
            return "MANNER_M2_F_M2";
        case MANNER_M1_M2:
            return "MANNER_M1_M2";
        case MANNER_M1_M1_F:
            return "MANNER_M1_M1_F";
        case MANNER_M1_F_M1:
            return "MANNER_M1_F_M1";
        case MANNER_M1_C:
            return "MANNER_M1_C";
        case MANNER_F_C:
            return "MANNER_F_C";
        case MANNER_F_F_F:
            return "MANNER_F_F_F";
        case MANNER_F_F_C:
            return "MANNER_F_F_C";
        default:
            return "UNKNOWN";
    }
}



// inline int GetIndexCS(int i, int nuci, int nuci_pair,int nucj, int nucx ,int len){//i : start posi, nuci :start nuc, nuci_pair : the nuc pair with nuci ,nucj:end nuc, nucx: single start, len : single length
//     return i*fourthPower_base_number*(SINGLE_MAX_LEN+1) + len * fourthPower_base_number+ nuci*cube_base_number+nuci_pair*square_base_number + nucj*base_number + nucx;
// }
// inline std::tuple<int, int, int, int, int, int> GetIndexTupleCS(int index_i_j) {
//     int i = index_i_j/(fourthPower_base_number*(SINGLE_MAX_LEN+1));
//     int temp = index_i_j % (fourthPower_base_number*(SINGLE_MAX_LEN+1));

//     int len = index_i_j/(fourthPower_base_number);
//     temp = index_i_j % (fourthPower_base_number);

//     int nuci = temp / (cube_base_number);
//     temp = temp % (cube_base_number);

//     int nuci_pair = temp  / square_base_number;
//     temp  = temp % square_base_number;

//     int nucj = temp  / base_number;
//     int nucx = temp  % base_number;

//     return std::make_tuple(i, nuci, nuci_pair,nucj, nucx, len);
// }

inline int GetIndex(int i, int nuci, int nucj) {
    return i*square_base_number+nuci*base_number+nucj;
}
inline int GetIndex1(int nuci, int nucj) {
    return nuci * base_number + nucj;
}
inline int GetOCTkey(int j, int nucj) { 
    // encode subinstance
    return j * base_number + nucj;
}

// speedup
inline int GetIndexSpeedup(int i, int nuci, int nuci1,int nucj_1, int nucj){//i : start posi, nuci :start nuc, nuci_pair : the nuc pair with nuci ,nucj:end nuc, nucx: single start, len : single length
    return i*fourthPower_base_number + nuci* cube_base_number+ nuci1*square_base_number + nucj_1*base_number + nucj;
}

inline std::tuple<int, int, int, int, int> GetIndexTupleSpeedup(int index_i_j) {
    int i = index_i_j/fourthPower_base_number;
    int temp = index_i_j % fourthPower_base_number;

    int nuci = temp/cube_base_number;
    temp = temp % cube_base_number;

    int nuci1 = temp / (square_base_number);
    temp = temp % (square_base_number);

    int nucj_1 = temp  / base_number;
    int nucj = temp  % base_number;

    return std::make_tuple(i, nuci,nuci1,nucj_1,nucj);
}

inline int GetIndexCS(int i, int nuci, int nuci_pair,int nucj, int nucx ,int len){//i : start posi, nuci :start nuc, nuci_pair : the nuc pair with nuci ,nucj:end nuc, nucx: single start, len : single length
    return i*cube_base_number*(SINGLE_MAX_LEN+1) + len * cube_base_number+ nuci*square_base_number + nucj*base_number + nucx;
}

inline std::tuple<int, int, int, int, int, int> GetIndexTupleCS(int index_i_j) {
    int i = index_i_j/(cube_base_number*(SINGLE_MAX_LEN+1));
    int temp = index_i_j % (cube_base_number*(SINGLE_MAX_LEN+1));

    int len = temp/(cube_base_number);
    temp = temp % (cube_base_number);

    int nuci = temp / (square_base_number);
    temp = temp % (square_base_number);

    int nucj = temp  / base_number;
    int nucx = temp  % base_number;

    return std::make_tuple(i, nuci, 0,nucj, nucx, len);
}

inline std::tuple<int, int, int> GetIndexTuple(int index_i_j) {
    int i = index_i_j / square_base_number;
    int nuc_index = index_i_j % square_base_number;
    int nuci = nuc_index / base_number;
    int nucj = nuc_index % base_number;

    return std::make_tuple(i, nuci, nucj);
}

template<typename T>
struct State
{
    T score;
    int index_1;
    int index_2;
    int index_3;
    int index_q;
    Manner MANNER;
    bool is_F_STEP = false;
    bool is_M1_STEP = false;
    int first_pair_pos = -1;
    int last_pair_pos = -1;
    int cross_pair_num = 0;
    int pair_num = 0;
    std::vector<int> outer_pairs;

    State() 
        : score(VALUE_MIN<T>()), index_1(-1), index_2(-1), index_3(-1), index_q(-1), 
          MANNER(NONE), is_F_STEP(false), is_M1_STEP(false), 
          first_pair_pos(-1), last_pair_pos(-1), cross_pair_num(0), pair_num(0) {}

    State(double score_, int index_1_, int index_2_, int index_3_, int index_q_, Manner MANNER_, int pair_num_ = 0)
        : score(score_), index_1(index_1_), index_2(index_2_), index_3(index_3_), index_q(index_q_), 
          MANNER(MANNER_), is_F_STEP(false), is_M1_STEP(false), 
          first_pair_pos(-1), last_pair_pos(-1), cross_pair_num(0), pair_num(pair_num_) {}

    State(double score_, int index_1_, int index_2_, int index_3_, int index_q_, Manner MANNER_, 
          int first_pair_pos_, int last_pair_pos_, int cross_pair_num_ = 0, int pair_num_ = 0)
        : score(score_), index_1(index_1_), index_2(index_2_), index_3(index_3_), index_q(index_q_), 
          MANNER(MANNER_), is_F_STEP(false), is_M1_STEP(false), 
          first_pair_pos(first_pair_pos_), last_pair_pos(last_pair_pos_), cross_pair_num(cross_pair_num_), pair_num(pair_num_) {}
};

template<typename T>
class AllTables {

public:
    std::vector<std::unordered_map<int, State<T>>> bestN;
    std::vector<std::vector<std::unordered_map<int, State<T>>>> bestS;
    std::vector<std::unordered_map<int, State<T>>> bestF;
    std::vector<std::unordered_map<int, State<T>>> bestC;
    std::vector<std::unordered_map<int, State<T>>> bestCS;
    std::vector<std::unordered_map<int, State<T>>> bestM1;
    std::vector<std::unordered_map<int, State<T>>> bestM2;
    std::vector<std::unordered_map<int, State<T>>> bestMulti;
    // sparse use
    std::vector<std::vector<std::array<State<T>, 257>>> bestSS;
    std::vector<std::vector<std::array<bool, 257>>> bestSS_check;
    std::vector<std::vector<std::unordered_map<int, State<T>>>> bestSC;
    //speedup[j][l][index]
    std::vector<std::vector<std::unordered_map<int, State<T>>>> speedup;

    AllTables(std::string rna_seq, int size_) {
        bestN = initi_vec(rna_seq, size_);
        bestS = initi_vec_S(rna_seq, size_, SINGLE_MAX_LEN+1);
        bestF = initi_vec(rna_seq, size_);
        bestC = initi_vec(rna_seq, size_);
        bestCS = initi_vec(rna_seq, size_);
        bestM1 = initi_vec(rna_seq, size_);
        bestM2 = initi_vec(rna_seq, size_);
        bestMulti = initi_vec(rna_seq, size_);
        // sparse
        bestSS = initi_vec_arr(rna_seq, size_, std::min(size_, SINGLE_MAX_LEN) + 1);
        bestSS_check = initi_vec_arr_check(rna_seq, size_, std::min(size_, SINGLE_MAX_LEN) + 1);
        bestSC = initi_vec_S(rna_seq, size_, size_ + 1);
        // speedup
        speedup = initi_vec_S(rna_seq, size_, SINGLE_MAX_LEN+1);//speedup
    }

    std::vector<std::unordered_map<int, State<T>>> initi_vec(std::string& rna_seq, int size_) {
        std::vector<std::unordered_map<int, State<T>>> seq_tables_(size_);
        return seq_tables_;
    }
    std::vector<std::vector<std::unordered_map<int, State<T>>>> initi_vec_S(std::string& rna_seq, int size_, int len) {
        std::vector<std::vector<std::unordered_map<int, State<T>>>> seq_tables_(size_,std::vector<std::unordered_map<int, State<T>>>(len));
        return seq_tables_;
    }
    std::vector<std::vector<std::array<State<T>, 257>>> initi_vec_arr(std::string &rna_seq, int size_, int len) {
        std::vector<std::vector<std::array<State<T>, 257>>> seq_tables_(size_, std::vector<std::array<State<T>, 257>>(len));
        return seq_tables_;
    }
    std::vector<std::vector<std::array<bool, 257>>> initi_vec_arr_check(std::string &rna_seq, int size_, int len) {
        std::vector<std::vector<std::array<bool, 257>>> seq_tables_(size_, std::vector<std::array<bool, 257>>(len));
        return seq_tables_;
    }

};


int BASE(const std::string& x) {
    static const std::unordered_map<std::string, int> baseMap = {
        {"A", 1},
        {"C", 2},
        {"G", 3},
        {"U", 4},
        {"G_AG1", 5},
        {"G_AG2", 6},
        {"U_AG1", 7},
        {"U_AG2", 8},
        {"A1", 9},
        {"A2", 10},
        {"G1", 11},
        {"G2", 12},
        {"G_CU", 13},
        {"U1", 14},
        {"C1", 15}
    };

    auto it = baseMap.find(x);
    if (it != baseMap.end()) {
        return it->second;
    } else {
        return 0;
    }
}

static const int EnrBASEArr [] = { -1, 1, 2, 3, 4, 3, 3, 4, 4, 1, 1, 3, 3, 3, 4, 2 };

int EnrBASE(int x) {
    return EnrBASEArr[x];
}


std::string CheckReBASE(int x) {
    static const std::unordered_map<int, std::string> baseMap = {
        {1, "A"},
        {2, "C"},
        {3, "G"},
        {4, "U"},
        {5, "G_AG1"},
        {6, "G_AG2"},
        {7, "U_AG1"},
        {8, "U_AG2"},
        {9, "A1"},
        {10, "A2"},
        {11, "G1"},
        {12, "G2"},
        {13, "G_CU"},
        {14, "U1"},
        {15, "C1"}
    };

    auto it = baseMap.find(x);
    if (it != baseMap.end()) {
        return it->second;
    } else {
        return "*";
    }
}

char reBASE(int x) {
    static const std::unordered_map<int, char> baseMap = {
        {1, 'A'},
        {2, 'C'},
        {3, 'G'},
        {4, 'U'},
        {5, 'G'},
        {6, 'G'},
        {7, 'U'},
        {8, 'U'},
        {9, 'A'},
        {10, 'A'},
        {11, 'G'},
        {12, 'G'},
        {13, 'G'},
        {14, 'U'},
        {15, 'C'},
        {-1, '*'}
    };

    auto it = baseMap.find(x);
    if (it != baseMap.end()) {
        return it->second;
    } else {
        return '*';
    }
}

void initialize(){
    // AU
    // UA
    std::vector<int> base_A_vec = {BASE("A"), BASE("A1"), BASE("A2")};
    std::vector<int> base_U_vec = {BASE("U"), BASE("U_AG1"), BASE("U_AG2"), BASE("U1")};

    for (int i = 0; i < base_A_vec.size(); i++) {
        for (int j = 0; j < base_U_vec.size(); j++) {
            _allowed_pairs[base_A_vec[i]][base_U_vec[j]] = true;
            _allowed_pairs[base_U_vec[j]][base_A_vec[i]] = true;
        }
    }

    //CG
    //GC
    std::vector<int> base_C_vec = {BASE("C"), BASE("C1")};
    std::vector<int> base_G_vec = {BASE("G"), BASE("G_AG1"), BASE("G_AG2"), BASE("G1"), BASE("G2"), BASE("G_CU")};
    
    for (int i = 0; i < base_C_vec.size(); i++) {
        for (int j = 0; j < base_G_vec.size(); j++) {
            _allowed_pairs[base_C_vec[i]][base_G_vec[j]] = true;
            _allowed_pairs[base_G_vec[j]][base_C_vec[i]] = true;
        }
    }

    //UG
    //GU
    for (int i = 0; i < base_U_vec.size(); i++) {
        for (int j = 0; j < base_G_vec.size(); j++) {
            _allowed_pairs[base_U_vec[i]][base_G_vec[j]] = true;
            _allowed_pairs[base_G_vec[j]][base_U_vec[i]] = true;
        }
    }
     
    // Arginine
    xcon_table[Arg][0][BASE("A")][BASE("G_AG1")] = true; //R
    xcon_table[Arg][0][BASE("C")][BASE("G_AG2")] = true; //R
    xcon_table[Arg][0][BASE("C")][BASE("G_CU")] = true; //R
    xcon_table[Arg][1][BASE("G_AG1")][BASE("A1")] = true; //R
    xcon_table[Arg][1][BASE("G_AG1")][BASE("G1")] = true; //R
    xcon_table[Arg][1][BASE("G_AG2")][BASE("A2")] = true; //R 
    xcon_table[Arg][1][BASE("G_AG2")][BASE("G2")] = true; //R
    xcon_table[Arg][1][BASE("G_CU")][BASE("C")] = true; //R
    xcon_table[Arg][1][BASE("G_CU")][BASE("U")] = true; //R

    // Leucine
    xcon_table[Leu][0][BASE("U")][BASE("U_AG1")] = true; //L
    xcon_table[Leu][0][BASE("C")][BASE("U_AG2")] = true; //L
    xcon_table[Leu][0][BASE("C")][BASE("U1")] = true; //L
    xcon_table[Leu][1][BASE("U_AG1")][BASE("A1")] = true; //L
    xcon_table[Leu][1][BASE("U_AG1")][BASE("G1")] = true; //L
    xcon_table[Leu][1][BASE("U_AG2")][BASE("A2")] = true; //L
    xcon_table[Leu][1][BASE("U_AG2")][BASE("G2")] = true; //L
    xcon_table[Leu][1][BASE("U1")][BASE("C")] = true; //L
    xcon_table[Leu][1][BASE("U1")][BASE("U")] = true; //L

    //Serine
    xcon_table[Ser][0][BASE("U")][BASE("C")] = true; //S
    xcon_table[Ser][0][BASE("A")][BASE("G")] = true; //S
    xcon_table[Ser][1][BASE("C")][BASE("U")] = true; //S
    xcon_table[Ser][1][BASE("C")][BASE("C")] = true; //S
    xcon_table[Ser][1][BASE("C")][BASE("A")] = true; //S
    xcon_table[Ser][1][BASE("C")][BASE("G")] = true; //S
    xcon_table[Ser][1][BASE("G")][BASE("U1")] = true; //S
    xcon_table[Ser][1][BASE("G")][BASE("C1")] = true; //S

}

//...[i][j]...
bool IsLegal_sub(std::vector<int> &con_seq, int base_i, int base_i1, int pos_i) {
    // j must be i+1
    int amino_ = con_seq[pos_i];
    int pos_i1 = pos_i + 1;
    // if ((pos_i / 3) == (pos_i1 / 3))
    if (pos_i % 3 != 2) {
        if (amino_ != normal_ami) {
            int amino_index = pos_i % 3;
            if (xcon_table[amino_][amino_index][base_i][base_i1]) {
                return true;
            } else {
                return false;
            }
        } else {
            return true;
        }
    } else {
        return true;
    }
}

//...[i][j]...
inline bool IsLegal(std::vector<int>& con_seq, int base_i, int base_i1, int pos_i){
    //j must be i+1
    int amino_ = con_seq[pos_i];
    int pos_i1 = pos_i+1;
    if((pos_i/3) == (pos_i1/3)) {
        if(amino_ != normal_ami) {
            int amino_index = pos_i%3;
            if(xcon_table[amino_][amino_index][base_i][base_i1]) {
                return true;
            } else {
                return false;
            }
        } else {
            return true;
        }   
    } else {
        return true;
    }
    
}

bool IsLegal_sparse(std::vector<int> &con_seq, int base_i, int base_i1, int pos_i) {
    return IsLegal_temp[pos_i][base_i][base_i1];
}

void IsLegal_init(std::vector<int> &con_seq) {
    int l = con_seq.size();

    IsLegal_temp.resize(l);
    for (int i = 0; i < l; i++) {
        for (int j = 0; j < 16; j++) {
            for (int k = 0; k < 16; k++) {
                IsLegal_temp[i][j][k] = IsLegal_sub(con_seq, j, k, i) ? 1 : 0;
            }
        }
    }
}

// trim from end (in place)
static inline void rtrim(std::string &s) {
    s.erase(std::find_if(s.rbegin(), s.rend(), [](unsigned char ch) {
        return !std::isspace(ch);
    }).base(), s.end());
}

/**
 * 將胺基酸序列（以單字母表示）轉換為對應的 RNA 序列，並將結果加入輸出列表。
 *
 * @param rna_seq_list  輸出參數：函式會在此向量末端新增一個由 ami_seq 翻譯得到的 RNA 字串。
 * @param ami_seq       輸入參數：代表一串胺基酸的單字母代號（例如 "ACDE..."）。注意目前為非常數參考，但函式本身不會修改該字串。
 *
 * 行為說明：
 * - 對 ami_seq 中的每個字元（視為單一胺基酸代號）取對應的字串鍵，從全域映射表 Amino_label 取得對應的 codon（例如三核苷酸或其他表示法）。
 * - 將每個取得的 codon 逐字元附加到暫存的 rna_seq 中，處理完所有胺基酸後，將整個 rna_seq 推入 rna_seq_list。
 *
 * 範例假設：
 * - Amino_label 使用的鍵為單字元字串（例如 "A"、"C"），對應值為欲附加的 RNA 字串（例如 "GCU"）。
 *
 * 例外與注意事項：
 * - 若 Amino_label 中找不到對應鍵，Amino_label.at(...) 會拋出 std::out_of_range。
 * - 目前函式簽名接受 std::string& ami_seq，但函式並未修改該參數；若希望表意更明確，建議改為 const std::string&。
 * - 函式會在 rna_seq_list 中新增一個元素，不會清除或覆寫已有元素。
 */
void ami_to_rna(std::vector<std::string>& rna_seq_list, std::string& ami_seq, std::string& ires_seq) {
    std::string rna_seq;
    std::string Amino1;
    std::string codon;
    for(int i = 0; i < ires_seq.size(); i++){
        rna_seq.push_back(ires_seq[i]=='T'?'U':ires_seq[i]);
    }
    for(int i = 0; i < ami_seq.size(); i++){
        Amino1 = ami_seq[i];
        codon = Amino_label.at(Amino1);
        for (int j = 0; j < codon.size(); j++){
            rna_seq.push_back(codon[j]);
        }       
    }
    rna_seq_list.push_back(rna_seq);
}

/**
 * 將給定的胺基酸序列轉換為整數序列並加入結果列表。
 *
 * 功能說明：
 *   - 對於輸入字串 ami_seq 的每一個字元 (胺基酸代號)，產生三個對應的整數值並依序加入到臨時向量 con_seq 中。
 *   - 轉換規則：
 *       'R' -> 推入三個 Arg  (Arg == 0)
 *       'L' -> 推入三個 Leu  (Leu == 1)
 *       'S' -> 推入三個 Ser  (Ser == 2)
 *       其他 -> 推入三個 normal_ami (normal_ami == -1)
 *   - 最後將該 con_seq 推入參數 con_seq_list（作為新的一個元素）。
 *
 * 注意事項：
 *   - con_seq_list 為輸出參數（以引用傳入），函式會在其末端新增一個 std::vector<int>。
 *   - 產生的 con_seq 長度為 3 * ami_seq.size()。
 *   - ami_seq 以非 const 引用傳入，但本函式不會修改它（可考慮改為 const std::string&）。
 *
 * 參數：
 *   - con_seq_list: 用來接收轉換後整數向量的列表 (std::vector<std::vector<int>>&)
 *   - ami_seq: 輸入的胺基酸字元序列 (std::string&)
 *
 * 回傳值：
 *   - void（結果透過 con_seq_list 傳出）
 */
void add_con_seq(std::vector<std::vector<int>>& con_seq_list, std::string& ami_seq, std::string& ires_seq) {
    std::vector<int> con_seq;
    char Amino1; 
    for(int i = 0; i < ires_seq.size(); i++){
        con_seq.push_back(normal_ami);
    }
    for(int i=0; i<ami_seq.size(); i++){
        Amino1 = ami_seq[i];
        if(Amino1=='R') {
            for(int j=0; j<3; j++) {
                con_seq.push_back(Arg); //R==0
            }
        } else if(Amino1=='L') {
            for(int j=0; j<3; j++) {
                con_seq.push_back(Leu); //L==1
            }
        } else if(Amino1=='S') {
            for(int j=0; j<3; j++) {
                con_seq.push_back(Ser); //S==2
            }
        } else {
            for(int j=0; j<3; j++) {
                con_seq.push_back(normal_ami); //-1
            }
        }
    }
    con_seq_list.push_back(con_seq);
}

void check_valid_ami(int seq_size, std::string result_seq, std::string& ami_seq, int ires_len) {
    std::string sub_str;
    std::string index;
    for(int i=0; i<seq_size; i++) {
        sub_str =  result_seq.substr(ires_len+(3*i),3);
        if(re_Amino_label.count(sub_str)) {
            index = re_Amino_label.at(sub_str);    
        } else {
            std::cout << "error aminoacid: ";
            std::cout << sub_str << std::endl;
            std::cout << "error index: ";
            std::cout << i << std::endl;
            break;
        }   
        ami_seq.push_back(index[0]);
        
    }
}

inline void log_CAI(std::vector<double>& cai_vector, std::vector<double>& log_cai_vector){

    for(int i = 0; i < cai_vector.size(); i++) {
        if(cai_vector[i] == 0) {
            log_cai_vector.push_back(-999999);
        } else {
            log_cai_vector.push_back(log(cai_vector[i]));// Round the number to three decimal places.
        }
        //else log_cai_vector.push_back(logf(cai_vector[i]));
    }
}

inline int getLastExtendedNuc(char amino_ ,std::string codon_){
    int last_nuc = -1;

    if(amino_ == 'R'){
        if(codon_ == "AGA")
            last_nuc = BASE("A1");
        if(codon_ == "AGG")
            last_nuc = BASE("G1");
        
        if(codon_ == "CGA")
            last_nuc = BASE("A2");
        if(codon_ == "CGG")
            last_nuc = BASE("G2");
        if(codon_ == "CGC")
            last_nuc = BASE("C");
        if(codon_ == "CGU")
            last_nuc = BASE("U");
        // {"CGU","R"}, {"CGC","R"}, {"CGA","R"}, {"CGG","R"}, {"AGA","R"}, {"AGG","R"},
    }
    else if(amino_ == 'L'){
        if(codon_ == "CUU")
            last_nuc = BASE("U");
        if(codon_ == "CUC")
            last_nuc = BASE("C");
        if(codon_ == "CUA")
            last_nuc = BASE("A2");
        if(codon_ == "CUG")
            last_nuc = BASE("G2");
        
        if(codon_ == "UUA")
            last_nuc = BASE("A1");
        if(codon_ == "UUG")
            last_nuc = BASE("G1");
        // {"CUU","L"}, {"CUC","L"}, {"CUA","L"}, {"CUG","L"}, {"UUA","L"}, {"UUG","L"},
    }
    else if(amino_ == 'S'){
        if(codon_ == "UCU")
            last_nuc = BASE("U");
        if(codon_ == "UCC")
            last_nuc = BASE("C");
        if(codon_ == "UCA")
            last_nuc = BASE("A");
        if(codon_ == "UCG")
            last_nuc = BASE("G");
        
        if(codon_ == "AGU")
            last_nuc = BASE("U1");
        if(codon_ == "AGC")
            last_nuc = BASE("C1");
        // {"UCU","S"}, {"UCC","S"}, {"UCA","S"}, {"UCG","S"}, {"AGU","S"}, {"AGC","S"},
    }
    else{
        last_nuc = BASE(std::string(1, codon_[2]));
    }
    return last_nuc;
}

bool isCSV(const std::string& file_path) {
    // Check if file_path ends with ".csv"
    return file_path.size() >= 4 && file_path.substr(file_path.size() - 4) == ".csv";
}

inline void read_CAI_table_csv(std::string csv_file_name, std::vector<double>& cai_vector_){
    std::ifstream cai_csv_file(csv_file_name);

     if (!cai_csv_file.is_open()) {
        std::cerr << "[Error] Cannot open csv file: " << csv_file_name << std::endl;
        return;
    }

    std::unordered_map<std::string, float> max_amino_cai_map;
    std::string line;
    while (std::getline(cai_csv_file, line)) {
        std::stringstream ss(line);
        std::string key1, key2;
        float value;

        std::getline(ss, key1, ',');  // GCA
        std::getline(ss, key2, ',');  // A
        ss >> value;

        cai_table_csv[key1] = value;
        auto it = max_amino_cai_map.find(key2);
        if (it == max_amino_cai_map.end()) {
            max_amino_cai_map[key2] = value;
        } else {
            if (value > it->second) {
                it->second = value;
            }
        }
    }

    cai_csv_file.close();

    // elements in CodonSet
    for (auto& codon_info : CodonSet) {
        std::string codon_ = codon_info[1];
        std::string amino_ = codon_info[0];
        auto it = cai_table_csv.find(codon_);
        if (it == cai_table_csv.end()) {
            std::cout << "[Error] codon " << codon_ << " not found in file: " << csv_file_name << std::endl;
            continue;  // skip or handle error
        }
        double cai_value = ((it->second) / max_amino_cai_map[amino_]);
        cai_vector_.push_back(cai_value);
    }

    // // debug: check the items in cai_table_csv
    // for (const auto& pair : cai_table_csv) {
    //     std::cout << "Codon: " << pair.first << ", CAI Value: " << pair.second << std::endl;
    // }
}

inline void initialize_CAI_table(std::vector<double> cai_vector_, bool is_DN){
    std::vector<double> cai_vector;

    log_CAI(cai_vector_, cai_vector);

    // create data structure
    // mapping of amino acid to [mapping of last nucleotide to CAI value]
    for (int k = 0; k < CodonSet.size(); ++k) {
        char amino_ = CodonSet[k][0][0];
        if (is_DN) {
            if (CodonSetCAIMap_DN.find(amino_) == CodonSetCAIMap_DN.end())
                CodonSetCAIMap_DN[amino_] = std::unordered_map<int, double>();
        } else {
            if (CodonSetCAIMap.find(amino_) == CodonSetCAIMap.end())
                CodonSetCAIMap[amino_] = std::unordered_map<int, double>();
        }
    }


    for (int i = 0; i < CodonSet.size(); ++i) {

        char amino_ = CodonSet[i][0][0];
        std::string codon_ = CodonSet[i][1];
        int last_nuc = BASE(std::string(1, codon_[2]));

        // 轉換成數字，方便後續處理
        if(amino_ == 'R'){
            if(codon_ == "AGA")
                last_nuc = BASE("A1");
            if(codon_ == "AGG")
                last_nuc = BASE("G1");
            
            if(codon_ == "CGA")
                last_nuc = BASE("A2");
            if(codon_ == "CGG")
                last_nuc = BASE("G2");
            if(codon_ == "CGC")
                last_nuc = BASE("C");
            if(codon_ == "CGU")
                last_nuc = BASE("U");
            // {"CGU","R"}, {"CGC","R"}, {"CGA","R"}, {"CGG","R"}, {"AGA","R"}, {"AGG","R"},
        }
        else if(amino_ == 'L'){
            if(codon_ == "CUU")
                last_nuc = BASE("U");
            if(codon_ == "CUC")
                last_nuc = BASE("C");
            if(codon_ == "CUA")
                last_nuc = BASE("A2");
            if(codon_ == "CUG")
                last_nuc = BASE("G2");
            
            if(codon_ == "UUA")
                last_nuc = BASE("A1");
            if(codon_ == "UUG")
                last_nuc = BASE("G1");
            // {"CUU","L"}, {"CUC","L"}, {"CUA","L"}, {"CUG","L"}, {"UUA","L"}, {"UUG","L"},
        }
        else if(amino_ == 'S'){
            if(codon_ == "UCU")
                last_nuc = BASE("U");
            if(codon_ == "UCC")
                last_nuc = BASE("C");
            if(codon_ == "UCA")
                last_nuc = BASE("A");
            if(codon_ == "UCG")
                last_nuc = BASE("G");
            
            if(codon_ == "AGU")
                last_nuc = BASE("U1");
            if(codon_ == "AGC")
                last_nuc = BASE("C1"); 
            // {"UCU","S"}, {"UCC","S"}, {"UCA","S"}, {"UCG","S"}, {"AGU","S"}, {"AGC","S"},
        }
        // 計算 MFECAI 的 CAI 項之值
        if(is_DN){
            double weight_ = (1-lambda)*cai_vector[i]; //*100
            CodonSetCAIMap_DN[amino_][last_nuc] = weight_;
            CalCAIMap_DN[codon_] = weight_;
        }
        else{
            double weight_ = LDCONST*lambda * cai_vector[i];//*100
            // CodonSetCAIMap[amino_][last_nuc] = int(weight_);
            // CalCAIMap[codon_] = int(weight_);
            CodonSetCAIMap[amino_][last_nuc] = weight_;
            CalCAIMap[codon_] = weight_;

        }
        unweighted_CAIMap[codon_] = cai_vector[i];
        // std::cout << "[Debug] Codon: " << codon_ << ", CAI Value: " << cai_vector[i] << std::endl;
    }
}

void check_ami_solution(std::string ami_seq, std::string rna_solution, int ires_len){
    std::string check_ami_seq;
    check_valid_ami(ami_seq.size(), rna_solution, check_ami_seq, ires_len);


    //check correct
    if(ami_seq != check_ami_seq) {
        std::cout << "Current backtracked amino acids sequence:" << std::endl;
        std::cout << check_ami_seq << "|" << ami_seq << std::endl;
        std::cout << "ERROR: Codon sequences cannot transfer into amino acids." << std::endl;
    }
}

template<typename T>
T GetCAIScore(const std::string& rna_solution,bool is_DN){
    T score = 0;
    if(is_DN) {
        for (int i = 0; i <= rna_solution.size() - 3; i += 3){
            std::string codon = rna_solution.substr(i, 3);
            score = score + CalCAIMap_DN[codon];
        }
    } else {
        for (int i = 0; i <= rna_solution.size() - 3; i += 3){
            std::string codon = rna_solution.substr(i, 3);
            score = score + CalCAIMap[codon];
        }
    }
    
    return score;
}

void PrintCalCAIMap(bool is_DN){
    if(is_DN) {
        for (const auto& pair : CalCAIMap_DN) {
            std::cout << "Codon: " << pair.first << ", CAI Value: " << pair.second << std::endl;
        }
    } else {
        for (const auto& pair : CalCAIMap) {
            std::cout << "Codon: " << pair.first << ", CAI Value: " << pair.second << std::endl;
        }
    }
}

double GetUnweghtedCAIScore(const std::string& rna_solution){
    double score = 0;
    for (int i = 0; i <= rna_solution.size() - 3; i += 3) {
        std::string codon = rna_solution.substr(i, 3);
        score = score + unweighted_CAIMap[codon];
    }
    return score;
}

void PrintUnweightedCAIMap(){
    for (const auto& pair : unweighted_CAIMap) {
        std::cout << "Codon: " << pair.first << ", Unweighted CAI Value: " << pair.second << std::endl;
    }
}

double round_up(double x){
    return round(x*1000000.0)/1000000.0;
}

int counter = 0;
double percent = 0;
std::string bar = "                                                 ";
void Processing(int size_) {
    counter ++;
    double real_precent = double(counter)/double(size_);
    if(real_precent >= percent) {
        percent += 0.02;
        bar = "=" + bar;
        bar = bar.substr(0,50);
    }
    std::cout << std::fixed<<std::setw(70)<< std::left<<("\rProcessing: [" + bar + "]  " + std::to_string(int(real_precent*100))) + "%"<<std::flush;
    
    if(size_-1 == counter) {
        std::cout <<std::fixed<<std::setw(70)<< std::left<<("\rProcessing: [" + bar + "]  100%")<<std::endl;
         counter = 0;
         percent = 0;
         bar = "                                                                                                    ";
    }
       
}

inline void PrintInfo(std::string output_txt,std::string output_csv,std::string file, int beamsize, std::string cai_file_path, double lambda, std::string objective, bool pareto, std::string circ_objective, bool is_rna_file,bool output){
    // std out information
    std::ofstream outputfile(output_txt);
    std::ofstream outputcsv(output_csv);

    /*AA file*/
    if(!is_rna_file) {
        if(output) std::cout << "Amino acid file: " << file << std::endl;
        outputfile << "Amino acid file: " << file << std::endl;
    } else {
        if(output) std::cout << "RNA file: " << file << std::endl;
        outputfile << "Amino acid file: " << file << std::endl;
    }

    /*CAI file*/
    if(output) std::cout << "Codon usage table: " << cai_file_path << std::endl;
    outputfile << "Codon usage table: " << cai_file_path << std::endl;

    // TODO
    /*initialize CVS file*/
    std::string csv_column = "UniPort ID, Protein length";
    if(circ_objective == "Non"){
        csv_column += ", Lambda, MFE, CAI, Run time";
    } else if(circ_objective == "vienna" || circ_objective == "mfold"){
        csv_column += ", Lambda, MFE, CAI, Run time, cMFE, cCAI, cRun time";
    } else if(circ_objective == "IRES"){
        csv_column += ", Lambda, CT_Penalty, MFE, CAI, crossTalkCnt, Run time, cMFE, cCAI, cCrossTalkCnt, cRun time";
    }
    outputcsv << csv_column;

    /*OJ function*/
    if (objective == "DN") {
        if(output)std::cout << "Objective function: DERNA" << std::endl;
        outputfile << "Objective function: DERNA" << std::endl;
    } else {
        if(output)std::cout << "Objective function: LinearDesign" << std::endl;
        outputfile << "Objective function: LinearDesign" << std::endl;
    }
    if(pareto) {
        if(output)std::cout << "Search mode: Pareto-optimal search" << std::endl;
        outputfile << "Search mode: Pareto-optimal search" << std::endl;
    }  else {
        if(output) {
            if(beamsize != 0)
                std::cout << "Search mode: Beam search" << std::endl;
            else std::cout << "Search mode: Exact search" << std::endl;
        }
        if(beamsize != 0)
            outputfile << "Search mode: Beam search" << std::endl;
        else outputfile << "Search mode: Exact search" << std::endl;
    }
    if(output) {
        if(beamsize != 0) 
            std::cout << "Beam size: " << beamsize << std::endl;
    } 
    if(beamsize != 0) 
        outputfile << "Beam size: " << beamsize << std::endl;
    // if(output)std::cout << "------------------------------------------ START ------------------------------------------" << std::endl;
    // outputfile << "------------------------------------------ START ------------------------------------------" << std::endl;

}