#include "Common.hpp"
#include "Meta.cpp"

/* codon translation table (NCBI table 11), indexed by 2-bit codon value */
char trans_tbl[] = {
    'F', 'F', 'L', 'L', 'S', 'S', 'S', 'S',
    'Y', 'Y', '*', '*', 'C', 'C', '*', 'W',
    'L', 'L', 'L', 'L', 'P', 'P', 'P', 'P',
    'H', 'H', 'Q', 'Q', 'R', 'R', 'R', 'R', 
    'I', 'I', 'I', 'M', 'T', 'T', 'T', 'T',
    'N', 'N', 'K', 'K', 'S', 'S', 'R', 'R', 
    'V', 'V', 'V', 'V', 'A', 'A', 'A', 'A',
    'D', 'D', 'E', 'E', 'G', 'G', 'G', 'G'
};
/* ab initio frameshift rescue: minimum coding-score gain over the truncated ORF */
constexpr float FS_SCORE_GAIN = 0.50F;
constexpr float FS_WEAK_TIS   = 0.01F;
/* single-genome size cutoff (bp) for the TIS reviser preset */
constexpr size_t SMALL_GENOME = 20000;
/* fragmented-assembly N50 cutoff (bp) for automatic meta selection */
constexpr size_t FRAGMENTED_N50 = 20000;

/* codons below are 2-bit encoded as T=0, C=1, A=2, G=3 */
/* start codons */
char ATG[]{2,0,3}, GTG[]{3,0,3}, TTG[]{0,0,3};
/* stop codons  */
char TAA[]{0,2,2}, TAG[]{0,2,3}, TGA[]{0,3,2};

class Clovers {
  /* clovers prediction task */
  private:
    bioinfo::genome    genome;  // genome read from input
    _time_t           start_t;  // program start time
    cxxopts::ParseResult args;  // program arguments
    bioinfo::orfs        orfs;  // open reading frames
    bioinfo::orfs       genes;  // putative genes
    str                 table;  // translation table
    str                  proc;  // procedure
    size_t      genome_size=0;  // total input length (bp)
    bool        revised=false;  // revise gene start site
    float             gc_cont;  // genome GC content
    /* ATG GTG TTG (AUG GUG UUG) */
    str_arr STARTS { ATG, GTG, TTG };
    /* TAA TAG TGA (UAA UAG UGA) */
    str_arr STOPS  { TAA, TAG, TGA };
    
    /* parse command-line arguments */
    static cxxopts::ParseResult parse_args(int argc, char* argv[]) {
        // executable file name
        str exe_name = utils::filename(argv[0]);
    
        /* set and parse parameters */
        cxxopts::Options options(exe_name);

        /* general parameters */
        options.add_options("General")
            ("h,help",     "Print help menu and exit.")

            ("q,quiet",    "Run quietly with no stderr output.")

            ("v,version",  "Print version info and exit.")
        #if defined(WEB)
            ("x,debug",    "Specify the debug file.",
             cxxopts::value<str>())
        #endif
            ("T,threads",  "Number of threads to use. (default: half)",
             cxxopts::value<uint32_t>());
        
        /* input/output parameters */
        options.add_options("Input/Output")
            ("i,input",    "Specify FASTA/Genbank/EMBL input file or their compressed versions (gzip). (default: stdin)",
            cxxopts::value<str>())
            
            ("o,output",   "Write results to the output file or '-' as stdout. (default: none)",
            cxxopts::value<str>())
            
            ("f,format",   "Select output format (gff, bed, gbk, gbk-full).",
            cxxopts::value<str>()->default_value("gff"))
            
            ("a,faa",      "Write protein translations to the selected file or '-' as stdout.",
            cxxopts::value<str>())
    
            ("d,fna",      "Write nucleotide sequences of genes to the selected file or '-' as stdout.",
            cxxopts::value<str>());
        
        /* clovers parameters */
        options.add_options("CDS-Finder")
            ("g,table",    "Specify a translation table to use (1, 4, 11, 15, 16, 25, auto).",
            cxxopts::value<str>()->default_value("11"))

            ("l,minlen",   "Specify the mininum length of putative genes.",
            cxxopts::value<uint32_t>()->default_value("90"))

            ("c,circ",     "Treat default topology as circular.")

            ("F,fs-fix",   "Enable conservative ab initio repair of one frameshift per predicted gene.")
        
            ("p,proc",     "Select procedure (single, meta, or auto). "
                           "Default: auto by assembly fragmentation.",
            cxxopts::value<str>())

            ("s,thres",    "Specify putative gene score threshold.",
            cxxopts::value<float>()->default_value("0.5"))
            
            ("t,train",    "Write (if none exists) or use the specified SVM training file.",
            cxxopts::value<str>());
        
        /* tri-tisa parameters */
        options.add_options("TIS-Reviser")
            ("M,model",    "Force the TIS reviser: 'hmm' (TriTISA), "
                           "'cnn' (TISA-CNN), or 'none' (output longest "
                           "ORFs).  Default: chosen by procedure and genome "
                           "size.",
            cxxopts::value<str>())
            
            ("R,rbs",      "Write (if none exists) or use the RBS training file.",
            cxxopts::value<str>());

        /* gol-reporter parameters */
        options.add_options("GOL-Reporter")
            ("L,min-olen", "Specify the mininum overlapped length between two genes.",
            cxxopts::value<uint32_t>()->default_value("120"))

            ("O,overlap",  "Write overlapped genes to the selected file (GFF3 format).",
            cxxopts::value<str>())

            ("A,amino",    "Write protein translations of overlapped genes to the selected file.",
            cxxopts::value<str>())

            ("D,nucl",     "Write nucleotide sequences of overlapped genes to the selected file.",
            cxxopts::value<str>());
        
        cxxopts::ParseResult args;
        
        try { 
            args = options.parse(argc, argv); 
        } catch (const std::exception& e) {
            std::cerr << "Error: " << e.what() 
                      << "\nUse '-h' or '--help' to show help info\n";
            ARG_ERR;
        }

        if (argc <= 1 || args.count("help")) {
            str help = options.help();
            help += "\nExample: " + options.program() +
                    " -i example.fa -o example.gff -c -f gff                 \n";
            Debug() << "- - - - - - - - - - - - - - - - - - - - - - - - - - - -\n"
                       "PROTEIN-CODING GENE RECOGNITION SYSTEM OF CLOVERS 1.2.6\n\n"
                       "Copyright:  (C) 2003-2026 TUBIC, Tianjin University    \n"
                       "Authors:    Zetong Z, You Z, Lin Y*, Gao F*            \n"
                       "Date:       December, 2026                             \n"
                       "Contact:    ylin@tju.edu.cn | fgao@tju.edu.cn          \n"
                       "- - - - - - - - - - - - - - - - - - - - - - - - - - - -\n"
                    << term::color_help(help);
            NON_ERR;
        } else if (args.count("version")) { std::cout << VERSION << "\n"; NON_ERR;
        } else if (args.count("quiet"))   { debug = &DEVNULL; };

        return args;
    }

    /* locate candidate ORFs on every scaffold with given start/stop codons */
    void locate_orfs(str_arr &starts, str_arr &stops, int minlen,
                     bool meta_edges = false) {
        orfs.clear();
        for (auto &seq : genome) {
            if (seq.len >= minlen) {
                orfs.locate_orfs(seq, starts, stops, minlen, meta_edges);
                if (proc != "Metagenome" && orfs.size() > 1000000) {
                    std::cerr << "\nError: too many candidate ORFs ( > 1000000)\n";
                    SUB_ERR;
                }
            } else Debug() << "Warning: skip " << seq.name << " (too short)\n";
        }
        
        if (orfs.size() <= 0) {
            std::cerr << "\nError: no candidate ORF was found.\n";
            SUB_ERR;
        } else { orfs.init(); }
    }

    /* pick the translation table with the largest fraction of high-scoring ORF length */
    str check_code() {
        static str_arr starts { ATG };
        static std::map<str, str_arr> stops = {
            {"11", { TAA, TAG, TGA }},
            {"16", { TAA, TGA }     },
            {"4",  { TAA, TAG }     },
        };
        char buff[128];
        str best_table; float max_score = -1;
        for (auto &it : stops) {
            int poslen = 0, sumlen = 0;
            locate_orfs(starts, it.second, MIN_LEN);
            Init_Scores(false);
            for (int i = 0; i < orfs.size(); i ++) {
                if (orfs[i].i_score > 0.5) poslen += orfs[i].len;
                sumlen += orfs[i].len;
            }
            float score = (float) poslen / sumlen;
            sprintf(buff, "%.3f", score);
            Debug() << format_log(str("Scoring Translation Table #")+it.first+":", buff);
            if (score > max_score) {
                best_table = it.first;
                max_score = score;
            }
        }

        return best_table;
    }

    /* assembly N50 used only when the procedure is selected automatically */
    size_t assembly_n50() const {
        std::vector<size_t> lengths;
        lengths.reserve(genome.size());
        size_t total = 0;
        for (const auto &seq : genome) {
            lengths.push_back(seq.len);
            total += seq.len;
        }
        std::sort(lengths.begin(), lengths.end(), std::greater<size_t>());
        size_t cumulative = 0;
        for (size_t length : lengths) {
            cumulative += length;
            if (cumulative >= total - cumulative) return length;
        }
        return 0;
    }

    /* Z-curve encode and run the GC-specific initial CDS model on a set */
    Clovers &Init_Scores(bioinfo::orfs &set, bool verbose) {
        zcurve::encode(set);
        int gc_intv[N_MODELS] = {0};
        for (int i = 0; i < set.size(); i ++) {
            float gc = set[i].gc_cont;
            int bin;
            if (gc < 0.20F) bin = 0;
            else if (gc >= 0.80F) bin = N_MODELS - 1;
            else bin = (int) ((gc - 0.20F) * 100.0F) + 1;
            gc_intv[bin] ++;
        }
        int offset = 0;
        if (verbose) Debug() << format_log("Initialization:", "0 %", true);
        for (int i = 0; i < N_MODELS; i ++) {
            model::mlp::predict(i, set, offset, gc_intv[i]);
            if (verbose) {
                Debug() << format_log("Initialization:", Str((int)(i*1.67))+" %", true);
                if (i == N_MODELS-1) Debug() << '\n';
            }
            offset += gc_intv[i];
        }
        return *this;
    }

  public:
    /* constructor: parse args, set threads and procedure */
    Clovers(int argc, char* argv[]) {
        start_t = SYSTEM_CLOCK now();
        auto start_time = SYSTEM_CLOCK to_time_t(start_t);
        std::ostringstream oss;
        oss << std::put_time(std::localtime(&start_time), "%Y-%m-%d %H:%M:%S");

        args = parse_args(argc, argv);

        Debug() << "\nPROTEIN-CODING GENE RECOGNITION SYSTEM OF CLOVERS\n\n"
                << format_log("Program Start Time:", oss.str())
                << format_log("Loaded Model:", "Prokaryote/Phage");

        str extensions;
        #ifdef _OPENMP
        #ifdef ZLIB
        extensions += " zlib";
        #endif
        extensions += " OpenMP";
        auto n_threads = std::max(1, omp_get_max_threads() / 2);
        if(args.count("threads")) {
            n_threads = (int) args["threads"].as<uint32_t>();
            if (n_threads < 1) {
                std::cerr << "\nError: number of threads should be at least 1\n";
                ARG_ERR;
            }
        }
        omp_set_num_threads(n_threads);
        Debug() << format_log("Threads Used: ", Str(n_threads));
        #endif
        #ifdef __AVX__
        extensions += " AVX/FMA";
        #endif
        if (extensions.empty()) extensions = "None";

        if (args.count("proc")) {
            str proc_arg = args["proc"].as<str>();
            for (auto &ch : proc_arg)
                ch = (char) std::tolower((unsigned char) ch);
            if (proc_arg == "meta") proc = "Metagenome";
            else if (proc_arg == "single") proc = "Single";
            else if (proc_arg == "auto") proc = "Auto";
            else {
                std::cerr << "\nError: unknown procedure '" << proc_arg
                          << "' (expected single, meta, or auto).\n";
                ARG_ERR;
            }
        } else {
            proc = "Auto";
        }

        Debug() << format_log("Extensions Enabled:", extensions);
        if (proc != "Auto") Debug() << format_log("Procedure:", proc);
    }

    /* read genome from input and compute overall GC content */
    Clovers &Load_Genome() {
        bool circ = (bool) args.count("circ");
        Debug() << format_log("Default Topology:", circ ? "Circular" : "Linear");
        str filename = args.count("input") ? args["input"].as<str>() : "";
        if (filename.empty()) filename = "-";
        utils::read_source(filename, genome, circ);
        size_t size = 0, gc_count = 0;
        for (auto &seq : genome) {
            size += seq.len;
            gc_count += seq.gc_count;
        }
        gc_cont = size ? (float) (100.0 * (double) gc_count / size) : 0.0F;
        genome_size = size;
        Debug() << format_log("Number of Scaffolds:", Str(genome.size()))
                << format_log("Genome Size:", Str(size) + " bp")
                << "GC Content:" << std::setw(36) << std::fixed << std::setprecision(2) << gc_cont << " %\n";
        if (proc == "Auto") {
            if (genome.size() == 1) {
                proc = "Single";
            } else {
                size_t n50 = assembly_n50();
                Debug() << format_log("Scaffold N50:", Str(n50) + " bp");
                proc = n50 < FRAGMENTED_N50 ? "Metagenome" : "Single";
            }
            Debug() << format_log("Procedure:", proc);
        }
        return *this;
    }

    /* Z-curve encode ORFs and score them with GC-specific MLP models. */
    Clovers &Init_Scores(bool debug=true) {
        return Init_Scores(orfs, debug);
    }

    /* select translation table; patch start/stop codons and trans_tbl accordingly */
    Clovers &Check_Table() {
        table = args["table"].as<str>();
        if (table == "auto") table = check_code();
        if (table == "1") {
            STARTS.assign({ ATG });
        } else if (table == "4") {
            STOPS. assign({ TAA, TAG });
            trans_tbl[14] = 'W';  // TGA -> Trp
        } else if (table == "15") {
            STOPS. assign({ TAA, TGA });
            trans_tbl[11] = 'Q';  // TAG -> Gln
        } else if (table == "16") {
            STOPS. assign({ TAA, TGA });
            trans_tbl[11] = 'L';  // TAG -> Leu
        } else if (table == "25") {
            STOPS. assign({ TAA, TAG });
            trans_tbl[14] = 'G';  // TGA -> Gly
        } else if (table != "11") {
            std::cerr << "\nError: unsupported translation table " << table << ".\n\n"
                         "Genetic code options: \n\n 1  - Standard\n"
                         " 4  - Mycoplasma, Spiroplasma\n"
                         " 11 - Bacteria, Archaea\n"
                         " 15 - Blepharisma Nuclear\n"
                         " 16 - Chlorophycean Mitochondria\n"
                         " 25 - Candidate Division SR1, Gracilibacteria\n\n"
                         "Please see https://www.ddbj.nig.ac.jp/ddbj/geneticcode-e.html.\n";
            ARG_ERR;
        }
        Debug() << format_log("Translation Table:", table);
        return *this;
    }

    /* locate candidate ORFs with the user-specified minimum length */
    Clovers &Locate_Orfs() {
        int minlen = (int)args["minlen"].as<uint32_t>();
        if (minlen < MIN_LEN) {
            std::cerr << "Error: mininum gene length should not be less than 75 nt\n";
            ARG_ERR;
        }
        Debug() << format_log("Mininum Gene Length:", Str(minlen) + " nt");
        bool repair = args.count("fs-fix");
        Debug() << format_log("Frameshift Repair:", repair ? "Enabled" : "Disabled");
        locate_orfs(STARTS, STOPS, minlen, proc == "Metagenome");
        Debug() << format_log("Number of Candidate ORFs:", Str(orfs.size()));
        return *this;
    }

    /* Try one conservative frameshift rescue per already-called gene */
    Clovers &Frameshifts() {
        if (!args.count("fs-fix")) return *this;

        bioinfo::orfs candidates;
        for (int i = 0; i < genes.size(); i ++) {
            const bioinfo::orf &item = genes[i];
            if (item.i_score < 0.5F || item.fs_kind
                || (item.edge_type != 0 && item.edge_type != 5)) continue;
            if (item.r_score > 0.0F && item.r_score < 0.7F) continue;
            bioinfo::orf candidate = item;
            if (!candidate.repair_frameshift()) continue;
            candidate.init();
            candidates.push_back(candidate);
        }
        if (candidates.size()) {
            candidates.init();
            Init_Scores(candidates, false);
        }

        int repaired = 0;
        std::vector<char> keep(genes.size(), 1);
        for (int i = 0; i < candidates.size(); i ++) {
            bioinfo::orf candidate = candidates[i];
            for (int j = 0; j < genes.size(); j ++) {
                if (!keep[j]) continue;
                bioinfo::orf &original = genes[j];
                if (original.family != candidate.family) continue;

                int absorbed = -1;
                for (int k = 0; k < genes.size(); k ++) {
                    const bioinfo::orf &neighbor = genes[k];
                    if (!keep[k] || k == j || neighbor.host != original.host
                        || neighbor.strand != original.strand
                        || neighbor.edge_type != 0
                        || neighbor.start < original.end
                        || neighbor.start >= candidate.end
                        || std::abs(candidate.end - neighbor.end) > MIN_LEN
                        || neighbor.r_score >= FS_WEAK_TIS
                        || neighbor.i_score < 0.9F) continue;
                    absorbed = k;
                    break;
                }
                int split_fragment = -1;
                /* A truncated 5' ORF and a strong ORF starting inside it are
                 * often two calls for one frameshifted CDS. In a linear scan,
                 * an ORF starting within MIN_LEN of the contig edge inherits
                 * the 5' seed marker; circular scans have no such edge, so
                 * mirror that boundary rule without merging ordinary
                 * four-base stop/start junctions. */
                bool allow_split = original.edge_type == 5
                    || (original.host->circ && original.start < (int) MIN_LEN);
                if (allow_split) {
                    for (int k = 0; k < genes.size(); k ++) {
                        const bioinfo::orf &neighbor = genes[k];
                        bool meaningful_overlap = original.edge_type == 5
                            || (neighbor.start > original.start
                                && neighbor.start + 4 < original.end);
                        if (!keep[k] || k == j
                            || neighbor.host != original.host
                            || neighbor.strand != original.strand
                            || neighbor.edge_type != 0
                            || !meaningful_overlap
                            || neighbor.start >= original.end
                            || std::abs(candidate.end - neighbor.end) > MIN_LEN
                            || neighbor.i_score < 0.5F) continue;
                        split_fragment = k;
                        break;
                    }
                }
                bool score_rescue =
                    candidate.i_score >= original.i_score + FS_SCORE_GAIN;
                bool absorbed_fragment =
                    absorbed >= 0 && original.r_score >= 0.7F
                    && candidate.i_score + 0.10F >= original.i_score;
                bool overlapping_fragment = split_fragment >= 0;
                /* Overlap adds direct evidence, so a split rescue can use a
                 * lower stand-alone coding threshold than other repairs. */
                float min_score = overlapping_fragment
                    ? std::max(0.5F, args["thres"].as<float>())
                    : std::max(0.7F, args["thres"].as<float>());
                if ((score_rescue || absorbed_fragment || overlapping_fragment)
                    && candidate.i_score >= min_score) {
                    bioinfo::orf &frozen = original;
                    candidate.c_score = frozen.c_score;
                    candidate.t_score = frozen.t_score;
                    candidate.idx = frozen.idx;
                    candidate.froze();
                    original = candidate;
                    if (absorbed >= 0) keep[absorbed] = 0;
                    if (split_fragment >= 0) keep[split_fragment] = 0;
                    repaired ++;
                }
                break;
            }
        }
        if (repaired) {
            genes.retain(keep);
            genes.reindex();
        }
        Debug() << format_log("Frameshift Repairs:", Str(repaired));
        return *this;
    }

    /* revise ORF start sites with the selected TIS reviser */
    Clovers &Revise_Orfs() {
        str tis_model;
        if (args.count("model")) {
            tis_model = args["model"].as<str>();
            for (auto &ch : tis_model)
                ch = (char) std::tolower((unsigned char) ch);
            if (tis_model != "hmm" && tis_model != "cnn"
                    && tis_model != "none") {
                std::cerr << "\nError: unknown TIS model '" << tis_model
                          << "' (expected hmm, cnn or none).\n";
                ARG_ERR;
            }
        } else if (proc == "Metagenome" || genome_size <= SMALL_GENOME) {
            tis_model = "cnn";
        } else {
            tis_model = "hmm";
        }
        Debug() << format_log("TIS Reviser:", tis_model == "cnn"
                    ? "TISA-CNN" : tis_model == "hmm"
                    ? "TriTISA" : "None (longest ORFs)");
        if (tis_model == "none") return *this;
        if (tis_model == "cnn") {
            model::cnn cnn_model(
                orfs, 5, 0.60F, genome_size < SMALL_GENOME);
            int n_revised = cnn_model.revise(0.70F);
            Debug() << format_log("ORFs with Revised Start:", Str(n_revised));
            revised = true;
            return *this;
        }
        Debug() << format_log("Revising RBS Model:", "Round #0", true);
        model::pmm model(orfs, table);

        str mfile;
        if (args.count("rbs")) mfile = args["rbs"].as<str>();
        if (utils::file_exists(mfile)) model.load(mfile);
        else {
            int_arr seeds = orfs.filter(300, 0.5, true);
            if (seeds.empty()) {
                Debug() << format_log("RBS Revision:", "skipped (no seeds)");
                return *this;
            }
            int round = 0;
            for (int order = 0; order <= 2; order ++) {  // Markov orders 0-2
                model.reset(order);
                for (int i = 0; i < 20; i ++) {
                    Debug() << format_log("Revising RBS Model:", str("Round #")+Str(++round), true);
                    model.train(seeds, STARTS);
                    if (model.revise(seeds) > 0.99) break;
                }
            }
        }
        model.revise_all(); 
        Debug() << '\n'; revised = true;
        if (!utils::file_exists(mfile)) model.dump(mfile);
        return *this;
    }

    /* score ORFs (single: genome-specific RBF-SVM; meta: unified CDS-MLP)
     * and yield putative genes */
    Clovers &Csvm_Scores() {
        if (proc == "Metagenome") {
            /* metagenomic route: unified CDS-MLP scoring */
            zcurve::encode(orfs);
            model::umlp umlp_model(orfs);
            umlp_model.classify(0.10F, 0.15F);
        } else {
            if (revised) zcurve::encode(orfs.concat());

            model::svm model(orfs);
            
            str mfile;
            if (args.count("train")) mfile = args["train"].as<str>();
            if (utils::file_exists(mfile)) model.load(mfile);
            else {
                Debug() << "Constructing Genome-Specific Gene Model (RBF-SVM)\n";
                model.sample(0.5, 0.05).train();
            }
            if (!utils::file_exists(mfile)) model.dump(mfile);
            model.predict();
            
        }
        orfs.yield(proc, args["thres"].as<float>(), genes);

        Debug() << format_log("Number of Putative Genes:", Str(genes.size()));
        return *this;
    }

    /* write gene predictions to the requested output files */
    Clovers &Save_Result() {
        str format = args["format"].as<str>();

        if (args.count("output")) {
            auto outfile = args["output"].as<str>();
            utils::write_output(outfile, genes, start_t, table, format);
        }

        if (args.count("faa")) {
            auto faaout = args["faa"].as<str>();
            utils::write_output(faaout, genes, start_t, table, "faa");
        }

        if (args.count("fna")) {
            auto fnaout = args["fna"].as<str>();
            utils::write_output(fnaout, genes, start_t, table, "fna");
        }
    #if defined(WEB)
        if (args.count("debug")) {
            auto debug_file = args["debug"].as<str>();
            int thres_len = (gc_cont < 45.0F || gc_cont >= 63.0F) ? 180 : 240;  // length cutoff varies with GC range
            int_arr indices = orfs.filter(thres_len, 1.0F);
            zcurve::save_bin(debug_file, orfs, indices);
        }
    #endif
        return *this;
    }

    /* GOL-Reporter: find and write overlapped gene pairs */
    Clovers &Report_Gols() {
        if (!args.count("overlap") && !args.count("amino") && !args.count("nucl"))
            return *this;

        auto pairs = bioinfo::orfs::overlap(args["min-olen"].as<uint32_t>(), genes);

        Debug() << format_log("Number of Overlapped Pairs:", Str(pairs.size()/2));  // two entries per pair

        if (args.count("overlap")) {
            str outfile = args["overlap"].as<str>();
            utils::write_output(outfile, pairs, start_t, table, "gff");
        }

        if (args.count("amino")) {
            auto faaout = args["amino"].as<str>();
            utils::write_output(faaout, pairs, start_t, table, "faa");
        }

        if (args.count("nucl")) {
            auto fnaout = args["nucl"].as<str>();
            utils::write_output(fnaout, pairs, start_t, table, "fna");
        }
        
        return *this;
    }

    /* destructor: print total elapsed time */
    ~Clovers() { 
        using namespace std::chrono;
        auto end_t = SYSTEM_CLOCK now();
        auto duration = duration_cast<milliseconds>(end_t - start_t);
        auto seconds = duration.count() / 1000.0;
        Debug() << "\nFinished in " << std::fixed << std::setprecision(3) << seconds << " s\n";
    }
};

int main(int argc, char *argv[]) {
    std::ios::sync_with_stdio(false);
    
    /* run the full gene prediction pipeline */
    Clovers(argc, argv)
        . Load_Genome()
        . Check_Table()
        . Locate_Orfs()
        . Init_Scores()
        . Revise_Orfs()
        . Csvm_Scores()
        . Frameshifts()
        . Save_Result()
        . Report_Gols();
}
