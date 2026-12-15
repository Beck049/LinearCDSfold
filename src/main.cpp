#include <cstring>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <sys/time.h>
#include <stack>
#include <tuple>
#include <cassert>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <string>
#include <map>
#include <set>
#include <limits>
#include <cctype>
#include <chrono>
#include <ctime>
#include <math.h>
#include <queue>

#include "LCDSfold.h"
#include "sparseCDSfold.h"
#include "circLCDSfold.h"
using namespace std;

// 輔助函式：檢查副檔名是否為 .fa 或 .fasta
bool isValidFastaExtension(const std::string& filename) {
    std::string lower_filename = filename;
    std::transform(lower_filename.begin(), lower_filename.end(), lower_filename.begin(), ::tolower);
    if (lower_filename.size() >= 3 && lower_filename.substr(lower_filename.size() - 3) == ".fa") {
        return true;
    }
    if (lower_filename.size() >= 6 && lower_filename.substr(lower_filename.size() - 6) == ".fasta") {
        return true;
    }
    return false;
}

int main(int argc, char** argv){
    std::string seq="";
    std::string objective ;
    std::string circ_objective ;
    std::ifstream fasta_file;
    std::ifstream cai_file;

    std::string rna_seq, ami_seq;
    std::vector<std::string> rna_seq_list, inseq_list, pid_list;
    std::vector<std::vector<int>> con_seq_list;
    std::vector<double> cai_vector;

    bool is_rna_file = false;
    bool show_score = false;
    show_processing = true;
    initialize();
    beamsize = 0;
    lambda = 0;
    pareto = false;
    is_beam_speedup = false;
    objective = "LD";
    circ_objective = "Non";
    bool is_circ = false;
    bool is_sparse = false;
    double threshold1 = 0.0025;
    double threshold2 = 0.00075;

    // 新增：IRES 與 crosspair penalty 變數
    std::string ires_file_path = "";
    crosspair_penalty = 0.0;
    std::string ires_id = "";
    std::string ires_seq = "";
    std::string ires_structure = "";

    InputParser input(argc, argv);
    if(input.cmdOptionExists("-h") || input.cmdOptionExists("--h") || input.cmdOptionExists("-help") || input.cmdOptionExists("--help")){
        PrintHelp();
        std::cout << std::endl;
        return 0;
    }else if(input.cmdOptionExists("-dev")){
        PrintHelp();
        std::cout
            << "  -rna:\n"
            << "         For checking if the calculation of RNA MFE is correct. Use this option if\n"
            << "         <SEQFILE> is RNA sequence fasta file.\n"
            << "  -score:\n"
            << "         Print the score of optimization.\n"
            << std::endl;
        return 0;
    }

    std::string file;
    if(argv[1][0] != '-' ){
        file = argv[1];
    }else{
        for (int i = 2; i < argc; ++i) { // Start from 1 to skip program name
            std::string arg_ = argv[i];
            std::string previous_arg_ = argv[i - 1];

            // Check if the argument does not start with "-"
            if (previous_arg_[0] != '-' && arg_[0] != '-') {
                file = arg_;
                break;
            }
            if ((previous_arg_ == "-rna" || previous_arg_ == "-score" || previous_arg_ == "-pstat") && arg_[0] != '-') {
                file = arg_;
                break;
            }
        }
    }
    
    if (FindOption(argc, argv, "-rna")) {
        std::cout << "RNA MODE:  <SEQFILE> is RNA sequence fasta file." << std::endl;
        std::cout << "Validating MFE calculation of a RNA file." << std::endl;
        std::cout << std::endl;
        is_rna_file = true;
    }


    show_score = FindOption(argc, argv, "-score");
    
    /*Objective function*/
    std::string objective_ = input.getCmdOption("-O");
    if (!objective_.empty()) {
        objective = objective_;
        if(objective == "DN") lambda = 1;//change default lambda 

        if (objective != "LD" && objective != "DN") {
            std::cerr << "Error: objective is not LD or DN." << std::endl;
            return 0;
        }
    }

    /*Circular Objective function*/
    std::string circ_objective_ = input.getCmdOption("-C");
    if (!circ_objective_.empty()) {
        circ_objective = circ_objective_;

        if (circ_objective != "vienna" && circ_objective != "mfold" && circ_objective != "IRES") {
            std::cerr << "Error: objective can only be vienna, mfold, or IRES." << std::endl;
            return 0;
        }
    }
    is_circ = (circ_objective != "Non");

    // 解析 -k: crosspair_penalty
    std::string k_str = input.getCmdOption("-k");
    if (!k_str.empty()) {
        try {
            crosspair_penalty = std::stod(k_str);
        } catch (const std::exception& e) {
            std::cerr << "Error: Invalid value for -k (crosspair_penalty): " << k_str << std::endl;
            return 1;
        }
    }

    /* 解析與讀取 -i: IRES file */
    ires_file_path = input.getCmdOption("-i");
    if (!ires_file_path.empty()) {
        if (!isValidFastaExtension(ires_file_path)) {
            std::cerr << "Error: IRES file must have .fa or .fasta extension: " << ires_file_path << std::endl;
            return 1;
        }

        std::ifstream ires_file(ires_file_path);
        if (!ires_file.is_open()) {
            std::cerr << "Error: Cannot open IRES file: " << ires_file_path << std::endl;
            return 1;
        }

        std::string line;
        while (std::getline(ires_file, line)) {
            // 去除前後空白與換行符
            rtrim(line);
            if (line.empty()) continue;

            if (line[0] == '>' || line[0] == ';') {
                std::stringstream ss(line.substr(1));
                ss >> ires_id;
            } else if (ires_seq.empty()) {
                // 第一筆非 Header 內容為 RNA 序列
                ires_seq = line;
            } else if (ires_structure.empty()) {
                // 第二筆內容為二級結構 (dot-bracket)
                ires_structure = line;
            }
        }
        ires_file.close();

        if (ires_seq.empty() || ires_structure.empty()) {
            std::cerr << "Error: Incomplete IRES file format. Expected Header, Sequence, and Dot-Bracket structure." << std::endl;
            return 1;
        }

        if (ires_seq.length() != ires_structure.length()) {
            std::cerr << "Error: IRES sequence length (" << ires_seq.length() 
                      << ") does not match dot-bracket structure length (" << ires_structure.length() << ")." << std::endl;
            return 1;
        }
    } else if (circ_objective == "IRES") {
        std::cerr << "Error: -C IRES was specified, but no -i <IRES_file> was provided." << std::endl;
        return 1;
    }

    if(!ires_seq.empty()){
        std::cout << "IRES ID: " << ires_id << std::endl << "IRES Sequence: " << ires_seq << std::endl << "IRES Structure: " << ires_structure << std::endl << "crosspair_penalty: " << crosspair_penalty << std::endl;
    }

    // Read sequence file 
    if (!file.empty()){
        bool start_sign_ = false;
        fasta_file.open(file);
        if (fasta_file.is_open()){
            while (std::getline(fasta_file, seq)){
                if (seq.empty()){
                    start_sign_ = false;
                    continue;
                }else if (seq[0] == '>' or seq[0] == ';'){
                    start_sign_ = true;
                    // push PID
                    std::stringstream ss(seq.substr(1));
                    std::string id;
                    if (ss >> id) {
                        pid_list.push_back(id);
                    } else {
                        pid_list.push_back("unknown");
                    }
                    // push sequence
                    if (!ami_seq.empty())
                        inseq_list.push_back(ami_seq);
                    ami_seq.clear();
                    continue;
                }else if(start_sign_){
                    rtrim(seq);
                    ami_seq += seq;
                }
            }
            if (!ami_seq.empty())
                inseq_list.push_back(ami_seq);
            fasta_file.close();
        }else{
            std::cerr << "Cannot open file:" << file << std::endl;
            return 0;
        }
    }else{
        for (seq; getline(cin, seq);){
            if (seq.empty()) continue;
            if (!isalpha(seq[0])){
                std::cerr << "Unrecognized sequence: " << seq << std::endl;
                continue;}
            pid_list.push_back("unknown");
            inseq_list.push_back(seq);
        }
    }

    /*switch mode*/
    bool use_beam_pruning = false;
    std::string mode_ = input.getCmdOption("-m");
    if (mode_.empty()) {
        mode_ = input.getCmdOption("--mode");
    }
    if (mode_.empty() || mode_ == "exact" || mode_ == "Exact" || mode_ == "sparse" || mode_ == "Sparse") {
        beamsize = 0;
    } else if (mode_ == "beam" || mode_ == "Beam") {
        use_beam_pruning = true;
        beamsize = 500; // default beam size
        // beamsize will be set later based on -b option
    } else if (mode_ == "beam2" || mode_ == "Beam2") {
        use_beam_pruning = true;
        beamsize = 500;
        is_beam_speedup = true;
    } else if (mode_ == "pareto" || mode_ == "Pareto") {
        pareto = true;
    } else {
        std::cerr << "Error: SEARCH_MODE " << mode_ << " is not recognized." << std::endl;
        return 0;
    }
    is_sparse = (mode_ == "sparse" || mode_ == "Sparse");

    /*beam search*/
    std::string beamsize_ = input.getCmdOption("-b");
    if (!beamsize_.empty() && use_beam_pruning)
        beamsize = stoi(beamsize_);


    /*threads (pthread exact search)*/
    std::string threads_ = input.getCmdOption("-p");
    if (!threads_.empty()) {
        num_threads = stoi(threads_);
        if (num_threads < 1) {
            std::cerr << "Error: THREADS must be a positive integer." << std::endl;
            return 0;
        }
        if (use_beam_pruning || is_sparse)
            std::cerr << "Warning: -p only applies to the exact search; ignored in beam/sparse mode." << std::endl;
        pthread_full_export = is_circ; // the circular composition scans whole tables
        // options for the scaling experiments
        pt_stat = FindOption(argc, argv, "-pstat");
        pt_diag_file = input.getCmdOption("-pdiag");
        if (!pt_diag_file.empty()) pt_stat = true;
        if (input.getCmdOption("-psched") == "static") pt_sched = 1;
        if (!input.getCmdOption("-pchunk").empty()) pt_chunk = stoi(input.getCmdOption("-pchunk"));
        if (!input.getCmdOption("-pin").empty()) pt_pin = stoi(input.getCmdOption("-pin"));
    }

    /*lambda*/
    std::string lambda_ = input.getCmdOption("-l");
    if (!lambda_.empty())  
        lambda = stof(lambda_);

    /*threshold*/
    std::string threshold1_ = input.getCmdOption("-t");
    if (threshold1_ == "") {
        threshold1_ = input.getCmdOption("--tau1");
    }
    if (!threshold1_.empty())
        threshold1 = stof(threshold1_);
    std::string threshold2_ = input.getCmdOption("-u");
    if (threshold2_ == "") {
        threshold2_ = input.getCmdOption("--tau2");
    }
    if (!threshold2_.empty())  
        threshold2 = stof(threshold2_);
    
    /*cai file*/
    std::string cai_file_path = "codon_usage_freq_table_human.csv";//default cai file (human)
    std::string cai_file_str = input.getCmdOption("-c");
    if (!cai_file_str.empty())
        cai_file_path = cai_file_str;

    if (isCSV(cai_file_path)){
        // std::cout << "[Debug] Reading CAI table from CSV file: " << cai_file_path << std::endl;
        read_CAI_table_csv(cai_file_path, cai_vector);
    } else {
        // in here, the input cai txt file must be relative cai values for codons in CodonSet order
        cai_file.open(cai_file_path);
        if (cai_file.is_open()){
            std::string line;
            while (std::getline(cai_file, line)) {
                std::string token;
                int pos = 0;      
                while ((pos = line.find(",")) != std::string::npos) {
                    token = line.substr(0, pos);
                    cai_vector.push_back(std::stof(token));
                    line.erase(0, pos + 1);
                }
                cai_vector.push_back(std::stof(line));
            }
        }else{
            if(!cai_file_str.empty()){
                std::cout << "[Error] Cannot open <CAIFILE>: " << cai_file_path << std::endl;
                return 0;
            }
        }

    }

    //Reading output file name
    std::string output_txt;
    std::string output_csv;
    if(input.cmdOptionExists("-o"))
        output_txt = input.getCmdOption("-o");//edited
    else output_txt = "result.txt";

    if(input.cmdOptionExists("-f"))
        output_csv = input.getCmdOption("-f");//edited
    else output_csv = "result.csv";

    if(pareto){
        objective = "DN";
        beamsize = 0;
    }

    PrintInfo(output_txt, output_csv, file, beamsize, cai_file_path, lambda, objective, pareto, circ_objective, is_rna_file, true);
    if(!is_rna_file){ // NORMAL MODE
        bool is_DN = (objective == "DN");
        std::cout << (is_DN? "====== DERNA =======" : "=== LinearDesign ===") << std::endl;
        for(int i = 0; i < inseq_list.size(); i++){
            timeval start, end;
            int sec, usec;
            string PID = pid_list[i];
            int protein_len = inseq_list[i].length();
            ami_seq = inseq_list[i];
            transform(ami_seq.begin(), ami_seq.end(), ami_seq.begin(), ::toupper);

            // mfold 要延長 2 倍
            if (circ_objective == "mfold") {
                ami_seq = ami_seq + ami_seq;
            }

            ami_to_rna(rna_seq_list, ami_seq, ires_seq);
            add_con_seq(con_seq_list, ami_seq, ires_seq);


            rna_seq = rna_seq_list[i];
            std::vector<int> con_seq = con_seq_list[i];

            if(pareto) {
                if(is_DN) {
                    Pareto_solution<double>(threshold1, threshold2, ires_seq, rna_seq, con_seq, ami_seq, cai_vector, output_txt, output_csv, show_score, PID, protein_len, ires_id, ires_seq.length());
                } else {
                    std::cerr << "Pareto 只支援 DERNA 不支援 Linear Design\n";
                }
            } else {
                // 輸出 Input Data Info
                std::cout << "Protein ID: " << PID << std::endl;
                std::cout << "Protein length: " << protein_len << std::endl;
                std::cout <<"Lambda: " << std::fixed << std::setprecision(3) << lambda << std::endl;
                if(ires_id != ""){
                    std::cout <<"IRES ID: " << ires_id << std::endl;
                    std::cout <<"IRES length: " << ires_seq.length() << std::endl;
                    std::cout <<"Crosspair Penalty: " << std::fixed << std::setprecision(3) << crosspair_penalty << std::endl;
                }
                if(lambda == 0 && is_DN)//prevent MFE not predictable
                    lambda += 0.00001;
                // Init Tables
                AllTables<double> alltables(rna_seq, rna_seq.size());
                initialize_CAI_table(cai_vector,is_DN);
                // 開始 Linear 計算
                gettimeofday(&start, 0);

                update_scalar(is_DN);
                initialize_Special_HP<double>(alltables, rna_seq, con_seq, ami_seq, ires_seq.length(), is_DN, is_sparse);
                if(is_sparse) {
                    SparseCDSfoldCAI<double>(alltables, rna_seq, con_seq, ami_seq, ires_seq.length(), is_DN);
                } else {
                    if(beamsize) {
                        LCDSfoldCAI_beam<double>(alltables, rna_seq, con_seq, ami_seq, ires_seq.length(), is_DN, is_beam_speedup);
                    } else {
                        LCDSfoldCAI_exact<double>(alltables, rna_seq, con_seq, ami_seq, ires_seq.length(), is_DN);
                    }
                }
                gettimeofday(&end, 0);
                
                //
                // examine_bestTable(alltables.bestC,  "bestC");
                // examine_bestTable(alltables.bestM1, "bestM1");
                // examine_bestTable(alltables.bestM2, "bestM2");
                // examine_bestTable(alltables.bestMulti, "bestMulti");
                // examine_bestTable(alltables.bestS, "bestSS");
                //

                // Backtrack 並輸出 Linear Result
                double TimeSpend = end.tv_sec - start.tv_sec + 0.000001 * (end.tv_usec - start.tv_usec);
                if (circ_objective == "mfold") {
                    // 1. 取得單倍長度 (nt) 與單倍胺基酸序列
                    int single_rna_len = protein_len * 3; // 或 rna_seq.size() / 2
                    std::string single_rna_seq = rna_seq.substr(0, single_rna_len);
                    std::string single_ami_seq = ami_seq.substr(0, protein_len);
                    std::vector<int> single_con_seq(con_seq.begin(), con_seq.begin() + single_rna_len);

                    // 2. 輸出 Linear Result
                    std::vector<pair<double,double>> sparse_result = result_output<double>(alltables, single_rna_seq, single_con_seq, single_ami_seq, output_txt, output_csv, PID, protein_len, ires_id, ires_seq.length(), TimeSpend, show_score, is_DN, is_sparse);
                } else {
                    std::vector<pair<double,double>> result = result_output<double>(alltables, rna_seq, con_seq, ami_seq, output_txt, output_csv, PID, protein_len, ires_id, ires_seq.length(), TimeSpend, show_score, is_DN, is_sparse);
                }

                // Circular RNA Reconstruction
                if(is_sparse) {
                    if (circ_objective == "vienna"){
                        std::vector<pair<double,double>> result_c = circular_compose_v2_sparse<double>( alltables, rna_seq, con_seq, ami_seq, ires_seq, output_txt, output_csv, PID, protein_len, TimeSpend, show_score, use_beam_pruning, is_DN);
                    } else if(circ_objective == "mfold") {
                        std::vector<pair<double,double>> result_c = circular_compose_m1_sparse<double>( alltables, rna_seq, con_seq, ami_seq, output_txt, output_csv, PID, protein_len, TimeSpend, show_score, use_beam_pruning, is_DN);
                    } else if (circ_objective == "IRES") {
                        std::vector<pair<double,double>> result_c = circular_compose_v2_sparse<double>( alltables, rna_seq, con_seq, ami_seq, ires_seq, output_txt, output_csv, PID, protein_len, TimeSpend, show_score, use_beam_pruning, is_DN);
                    }
                } else {
                    if (circ_objective == "vienna"){
                        std::vector<pair<double,double>> result_c = circular_compose_v2<double>( alltables, rna_seq, con_seq, ami_seq, ires_seq, output_txt, output_csv, PID, protein_len, TimeSpend, show_score, use_beam_pruning, is_DN);
                    } else if (circ_objective == "mfold") {
                        std::vector<pair<double,double>> result_c = circular_compose_m1<double>( alltables, rna_seq, con_seq, ami_seq, output_txt, output_csv, PID, protein_len, TimeSpend, show_score, use_beam_pruning, is_DN);
                    } else if (circ_objective == "IRES") {
                        std::vector<pair<double,double>> result_c = circular_compose_v2<double>( alltables, rna_seq, con_seq, ami_seq, ires_seq, output_txt, output_csv, PID, protein_len, TimeSpend, show_score, use_beam_pruning, is_DN);
                    }
                }
            }
        }    
    } else { //RNA MODE
        lambda = 0;
        std::cout << "RNA file: " << file << std::endl;
        std::cout << "Beam size: " << beamsize << std::endl;
        
        for(int i = 0; i < inseq_list.size(); i++){
            timeval start, end;
            int sec, usec;
            string PID = pid_list[i];
            int protein_len = inseq_list[i].length();
            rna_seq = inseq_list[i];
            std::vector<int> con_seq(rna_seq.size(), normal_ami);
            AllTables<double> alltables(rna_seq, rna_seq.size());
            gettimeofday(&start, 0);
            initialize_Special_HP<double>(alltables, rna_seq, con_seq, ami_seq, ires_seq.length(), false);
            LCDSfoldCAI_exact<double>(alltables, rna_seq, con_seq, ami_seq, ires_seq.length(), false);
            gettimeofday(&end, 0);
            
            double TimeSpend = end.tv_sec - start.tv_sec + 0.000001 * (end.tv_usec - start.tv_usec);
            std::vector<pair<double,double>> result = result_output<double>(alltables, rna_seq, con_seq, ami_seq, output_txt, output_csv, PID, protein_len, ires_id, ires_seq.length(), TimeSpend, show_score, true, is_sparse);

        }

    }
    return 0;
}
