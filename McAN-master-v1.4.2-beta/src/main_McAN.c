//
// Created by lun on 3/3/21.
//
//#define DEBUG

#include <stdio.h>
#include <stdlib.h>
//#include <getopt.h>
#include <string.h>
#include <stdbool.h>
#include "optionparser.h"

//#ifdef MUTILTHREADING
//void hapNetDirected_inputMask_sysMem( const char * str_mut, const char * str_meta, const char * str_minFreq, const char * str_maxvirus, const char * str_folder, char *str_sitemask, int nThread);
//#else
//void hapNetDirected_inputMask_sysMem( const char * str_mut, const char * str_meta, const char * str_minFreq, const char * str_maxvirus, const char * str_folder, char *str_sitemask);
//#endif
#ifdef MUTILTHREADING
void hapNetDirected(const char * str_vcf, const char * str_mut, const char * str_meta, const char * str_minFreq, const char * str_maxvirus, const char * str_prefix, char *str_sitemask, int* outFrmt, bool clustering, int nThread);
#else
void hapNetDirected(const char * str_vcf, const char * str_mut, const char * str_meta, const char * str_minFreq, const char * str_maxvirus, const char * str_prefix, char *str_sitemask, int* outFrmt, bool clustering);
#endif

void opt__printStr(char * arg, char * opt){
    printf("%s = ", opt);
    if( NULL ==  arg){
        printf("NULL\n");
    }
    else{
        printf("%s\n", arg);
    }
}

void printAllArg( char * str_mut, char * str_sta_anno, char * str_meta, char * str_minFreq, char * str_maxvirus, char * str_prefix, bool bool_help ){
    //head
    printf("\n###ALL ARGUMENTS START###\n");
    //contents
    opt__printStr(str_mut, "mutation");
    opt__printStr(str_sta_anno, "staanno");
    opt__printStr(str_meta, "meta");
    opt__printStr(str_minFreq, "minfreq");
    opt__printStr(str_maxvirus, "maxvirus");
    opt__printStr(str_prefix, "outPrefix");
    printf("%s = %d\n", "help", bool_help);
    //end
    printf("###ALL ARGUMENTS ###\n");
}

void version() {
    printf("McAN v1.4.2\n");
}

void help(){
    printf("Usage: McAN [option]...\n");
    printf("       McAN vcf2mut [option]...\n");
    printf("       McAN genDataset [option]...\n");
    printf("       McAN siteMask [option]...\n");
    printf("       McAN fastCommunity [option]...\n\n");

    printf("Options:\n");
    printf("  -f, --vcf <file>              input vcf file\n");
    printf("  -u, --mutation <file>         input mutation file\n");
    printf("  -m, --meta <file>             input meta file\n");
    printf("  -s, --sitemask <file>         input sitemask file [optional]\n");
    printf("  -q, --minfreq <double>        filter out variants with frequency < minfreq [default: 0]\n");
    printf("  -x, --max-nsample <int>       maximum number of samples [default: Inf]\n");
#ifdef MUTILTHREADING
    printf("  -t, --nthread <int>           number of worker threads [default: 1]\n");
#endif
    printf("  -c, --clustering              infer community structure of networks\n");
    printf("  -o, --out <prefix>            prefix for output files\n");
    printf("  -J, --oJSON                   output network with JSON format\n");
    printf("  -T, --oTSV                    output network with TSV format\n");
    printf("  -G, --oGraphML                output network with GraphML format\n");
    printf("  -M, --oMutation               convert vcf into mutation format and output\n\n");

    printf("  -h, --help                    display this help and exit\n");
    printf("  -v, --version                 output version information and exit\n");
}

enum EOption {
    Evcf = 0,
    Emutation,
    Emeta,
    Esitemask,
    Eminfreq,
    Emaxnsample,
#ifdef MUTILTHREADING
    Enthread,
#endif
    Eclustering,
    Eout,
    EoJSON,
    EoTSV,
    EoGraphML,
    EoMutation,
    Eversion,
    Ehelp,
    ELast
};

typedef struct {
    const char* vcf;
    const char* mutation;
    const char* meta;
    const char* sitemask;
    const char* minfreq;
    const char* maxnsample;
#ifdef MUTILTHREADING
    int nthread;
#endif
    bool clustering;
    const char* outPrefix;
    int outFrmt[4];
    bool version;
    bool help;
    bool used[ELast];
} Argument;

int argParser(void* ptr, Arg a) {
    Argument* arg = (Argument*)ptr;
    int i = a.id;
    const char* val = a.val;

    if (arg->used[i])
        return ERepeated;
    arg->used[i] = true;

    char* pEnd;
    int inum = 0;

#ifdef MUTILTHREADING
    if (i == Emaxnsample || i == Enthread) {
#else
    if (i == Emaxnsample) {
#endif
        inum = (int)strtol(val, &pEnd, 10);
        if (*pEnd != 0)
            return EInvalid;
    }

    switch (i)
    {
    case Evcf:
        arg->vcf = val;
        break;
    case Emutation:
        arg->mutation = val;
        break;
    case Emeta:
        arg->meta = val;
        break;
    case Esitemask:
        arg->sitemask = val;
        break;
    case Eminfreq:
        arg->minfreq = val;
        break;
    case Emaxnsample:
        arg->maxnsample = val;
        break;
#ifdef MUTILTHREADING
    case Enthread:
        arg->nthread = inum;
        break;
#endif
    case Eclustering:
        arg->clustering = true;
        break;
    case Eout:
        arg->outPrefix = val;
        break;
    case EoJSON:
        arg->outFrmt[0] = 1;
        break;
    case EoTSV:
        arg->outFrmt[1] = 1;
        break;
    case EoGraphML:
        arg->outFrmt[2] = 1;
        break;
    case EoMutation:
        arg->outFrmt[3] = 1;
        break;
    case Eversion:
        version();
        return ESuccessEnd;
    case Ehelp:
        help();
        return ESuccessEnd;
    default:
        return EInvalid;
    }

    return ESuccess;
}

bool getOptions(int argc, char* argv[], Argument* arg) {
    if (argc <= 1) {
        help();
        return false;
    }

    static const Option options[] = {
        { "--vcf", 1, Evcf },
        { "--mutation", 1, Emutation },
        { "--meta", 1, Emeta },
        { "--sitemask", 1, Esitemask },
        { "--minfreq", 1, Eminfreq },
        { "--max-nsample", 1, Emaxnsample },
#ifdef MUTILTHREADING
        { "--nthread", 1, Enthread },
#endif
        { "--clustering", 0, Eclustering },
        { "--out", 1, Eout },
        { "--oJSON", 0, EoJSON },
        { "--oTSV", 0, EoTSV },
        { "--oGraphML", 0, EoGraphML },
        { "--oMutation", 0, EoMutation },
        { "--version", 0, Eversion },
        { "--help", 0, Ehelp },
        { "-f", 1, Evcf },
        { "-u", 1, Emutation },
        { "-m", 1, Emeta },
        { "-s", 1, Esitemask },
        { "-q", 1, Eminfreq },
        { "-x", 1, Emaxnsample },
#ifdef MUTILTHREADING
        { "-t", 1, Enthread },
#endif
        { "-c", 0, Eclustering },
        { "-o", 1, Eout },
        { "-J", 0, EoJSON },
        { "-T", 0, EoTSV },
        { "-G", 0, EoGraphML },
        { "-M", 0, EoMutation },
        { "-v", 0, Eversion },
        { "-h", 0, Ehelp }
    };

    return parseCommandLine(argc, argv, options, LENGTH_OF(options), 1, 1, argParser, arg);
}

void opt_hapNet(int argc, char **argv){
    //all argv
    char * str_vcf = NULL;
    char * str_mut = NULL;
    //char * str_sta_anno = NULL;
    char * str_meta = NULL;
    char * str_minFreq = NULL;
    char * str_maxvirus = NULL;
    char * str_prefix = NULL;
    char * str_sitemask = NULL;
#ifdef MUTILTHREADING
    int nThread = 1;
#endif
    bool clustering = false;
    int outFrmt[4];
    outFrmt[0] = outFrmt[1] = outFrmt[2] = outFrmt[3] = 0;
    //bool bool_help = false;
    //bool bool_version = false;

    Argument arg;
    memset(&arg, 0, sizeof(arg));
#ifdef MUTILTHREADING
    arg.nthread = 1;
#endif
    if (!getOptions(argc, argv, &arg))
        exit(EXIT_FAILURE);
    else if (arg.used[Ehelp] || arg.used[Eversion])
        exit(EXIT_SUCCESS);

    if (arg.vcf) {
        str_vcf = (char *)malloc(sizeof(char) * (1 + strlen(arg.vcf))); // the last char store '\0'
        strcpy(str_vcf, arg.vcf);
    }

    if (arg.mutation) {
        str_mut = (char *)malloc(sizeof(char) * (1 + strlen(arg.mutation))); // the last char store '\0'
        strcpy(str_mut, arg.mutation);
    }

    if (arg.meta) {
        str_meta = (char *)malloc(sizeof(char) * (1 + strlen(arg.meta)));
        strcpy(str_meta, arg.meta);
    }

    if (arg.minfreq) {
        str_minFreq = (char *)malloc(sizeof(char) * (1 + strlen(arg.minfreq)));
        strcpy(str_minFreq, arg.minfreq);
    }

    if (arg.maxnsample) {
        str_maxvirus = (char *)malloc(sizeof(char) * (1 + strlen(arg.maxnsample)));
        strcpy(str_maxvirus, arg.maxnsample);
    }

    if (arg.outPrefix) {
        str_prefix = (char *)malloc(sizeof(char) * (1 + strlen(arg.outPrefix)));
        strcpy(str_prefix, arg.outPrefix);
    }

    if (arg.sitemask) {
        str_sitemask = (char *)malloc(sizeof(char) * (1 + strlen(arg.sitemask)));
        strcpy(str_sitemask, arg.sitemask);
    }

#ifdef MUTILTHREADING
    nThread = arg.nthread;
#endif
    clustering = arg.clustering;
    memcpy(outFrmt, arg.outFrmt, sizeof(outFrmt));

    //read all arg
//    int c;
//    int digit_optind = 0;
//    while (1) {
//        int this_option_optind = optind ? optind : 1;
//        int option_index = 0;
//        static struct option long_options[] = {
//                {"vcf", required_argument, 0, 0},
//                {"mutation", required_argument, 0, 0},
//                //{"staanno", required_argument, 0, 0},
//                {"meta", required_argument, 0, 0},
//                {"minfreq", required_argument, 0, 0},
//                {"maxnsample", required_argument, 0, 0},
//                {"outDir", required_argument, 0, 0},
//                {"sitemask", required_argument, 0, 0},
//#ifdef MUTILTHREADING
//                {"nthread", required_argument, 0, 0},
//#endif
//                {"oJSON", no_argument, 0, 0},
//                {"oTSV", no_argument, 0, 0},
//                {"oGraphML", no_argument, 0, 0},
//                {"oMutation", no_argument, 0, 0},
//                {"help", no_argument, 0, 0},
//                {"version", no_argument, 0, 0},
//                {0,         0,                 0,  0 }
//        };
//        c = getopt_long(argc, argv, "",
//                        long_options, &option_index);
//        if (c == -1)
//            break;
//
//        switch (c) {
//            case 0:
//                if(0 == strcmp(long_options[option_index].name, "vcf")){
//                    str_vcf = (char *)malloc(sizeof(char) * (1+strlen(optarg))); // the last char store '\0'
//                    strcpy(str_vcf, optarg);
//                }
//                else if(0 == strcmp(long_options[option_index].name, "mutation")){
//                    str_mut = (char *)malloc(sizeof(char) * (1+strlen(optarg))); // the last char store '\0'
//                    strcpy(str_mut, optarg);
//                }
//                //else if( 0 == strcmp(long_options[option_index].name, "staanno") ){
//                //    str_sta_anno = (char *)malloc(sizeof(char) * (1+strlen(optarg)));
//                //    strcpy(str_sta_anno, optarg);
//                //}
//                else if(0 == strcmp(long_options[option_index].name, "meta")){
//                    str_meta = (char *)malloc(sizeof(char) * (1+strlen(optarg)));
//                    strcpy(str_meta, optarg);
//                }
//                else if( 0 == strcmp(long_options[option_index].name, "minfreq") ){
//                    str_minFreq = (char *)malloc(sizeof(char) * (1+strlen(optarg)));
//                    strcpy(str_minFreq, optarg);
//                }
//                else if( 0 == strcmp(long_options[option_index].name, "maxnsample") ){
//                    str_maxvirus = (char *)malloc(sizeof(char) * (1+strlen(optarg)));
//                    strcpy(str_maxvirus, optarg);
//                }
//                else if (0 == strcmp(long_options[option_index].name, "outDir")){
//                    str_folder = (char *)malloc(sizeof(char) * (1+strlen(optarg)));
//                    strcpy(str_folder, optarg);
//                }
//                else if (0 == strcmp(long_options[option_index].name, "sitemask")){
//                    str_sitemask = (char *)malloc(sizeof(char) * (1+strlen(optarg)));
//                    strcpy(str_sitemask, optarg);
//                }
//#ifdef MUTILTHREADING
//                else if (0 == strcmp(long_options[option_index].name, "nthread")){
//                    nThread = atoi(optarg);
//                    if (nThread < 1) {
//                        fprintf(stderr, "Number of threads should not be less than 1.\n");
//                        exit(1);
//                    }
//                }
//#endif
//                else if (0 == strcmp(long_options[option_index].name, "oJSON")){
//                    outFrmt[0] = 1;
//                }
//                else if (0 == strcmp(long_options[option_index].name, "oTSV")){
//                    outFrmt[1] = 1;
//                }
//                 else if (0 == strcmp(long_options[option_index].name, "oGraphML")){
//                    outFrmt[2] = 1;
//                }
//                 else if (0 == strcmp(long_options[option_index].name, "oMutation")){
//                    outFrmt[3] = 1;
//                }
//                else if (0 == strcmp(long_options[option_index].name, "help")){
//                    bool_help = true;
//                }
//                else if (0 == strcmp(long_options[option_index].name, "version")){
//                    bool_version = true;
//                }
//                break;
//            case '?':
//                break;
//
//            default:
//                printf("?? getopt returned character code 0%o ??\n", c);
//        }
//    }
//    if (optind < argc) {
//        printf("non-option ARGV-elements: ");
//        while (optind < argc)
//            printf("%s ", argv[optind++]);
//        printf("\n");
//    }
    //run
    //if(true == bool_help){
    //    help();
    //    exit(0);
    //}
    //else if(true == bool_version){
    //    version();
    //    exit(0);
    //}
    /*else*/ if(!str_vcf && !str_mut) {
        fprintf(stderr, "No input file.\n");
        exit(1);
    }
    else if(str_vcf && str_mut) {
        fprintf(stderr, "Duplicate input file.\n");
        exit(1);
    }
    else if(!str_meta) {
        fprintf(stderr, "No input meta file.\n");
        exit(1);
    }
    else if(!str_prefix) {
        fprintf(stderr, "No prefix for output files.\n");
        exit(1);
    }
#ifdef MUTILTHREADING
    else if (nThread < 1) {
        fprintf(stderr, "Number of threads should not be less than 1.\n");
        exit(1);
    }
#endif
    else{//run all
        if (str_mut && outFrmt[3]) {
            fprintf(stderr, "Take mutation format as input file. Option '-M, --oMutation' is ignored.\n");
            outFrmt[3] = 0;
        }
        if (outFrmt[0] + outFrmt[1] + outFrmt[2] + outFrmt[3] == 0) {
            fprintf(stderr, "At least one output file format is required.\n");
            exit(1);
        }
#ifdef DEBUG
        printAllArg( str_mut, str_sta_anno, str_meta, str_minFreq, str_maxvirus, str_prefix, bool_help );
#endif
        //hapNetAll( str_mut, str_sta_anno, str_meta, str_minFreq, str_maxvirus, str_folder );
        //hapNetDirected_inputMask( str_mut, str_meta, str_minFreq, str_maxvirus, str_folder, str_sitemask );
//#ifdef MUTILTHREADING
//        hapNetDirected_inputMask_sysMem(str_mut, str_meta, str_minFreq, str_maxvirus, str_folder, str_sitemask, nThread);
//#else
//        hapNetDirected_inputMask_sysMem(str_mut, str_meta, str_minFreq, str_maxvirus, str_folder, str_sitemask);
//#endif
        version();
        printf("\n");
#ifdef MUTILTHREADING
        hapNetDirected(str_vcf, str_mut, str_meta, str_minFreq, str_maxvirus, str_prefix, str_sitemask, outFrmt, clustering, nThread);
#else
        hapNetDirected(str_vcf, str_mut, str_meta, str_minFreq, str_maxvirus, str_prefix, str_sitemask, outFrmt, clustering);
#endif
    }
    //free
    free(str_vcf);
    str_vcf = NULL;
    free(str_mut);
    str_mut = NULL;
    free(str_prefix);
    str_prefix = NULL;
    //free(str_sta_anno);
    //str_sta_anno = NULL;
    free(str_minFreq);
    str_minFreq = NULL;
    free(str_maxvirus);
    str_maxvirus = NULL;
    free(str_meta);
    str_meta = NULL;
    free(str_sitemask);
    str_sitemask = NULL;
}

int main_McAN(int argc, char* argv[]) {
#ifdef DEBUG
    clock_t start, end;
    double duration;
    start = clock();
#endif

    opt_hapNet(argc, argv);

#ifdef DEBUG
    end = clock();
    duration = -((double)(start - end)) / CLOCKS_PER_SEC;
    if(duration < 0){
        duration = 0;
    }
    printf("\n###RUNNING TIME START###\n");
    printf("running time = %f s\n", duration);
    printf("###RUNNING TIME END###\n");
    printf("\nEND\n");
#endif
    return 0;
}
