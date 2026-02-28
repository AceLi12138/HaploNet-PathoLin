#include <string.h>

//#define DEBUG

int main_vcf2mut(int argc, char* argv[]);
int main_genDataset(int argc, char* argv[]);
int main_siteMask(int argc, char* argv[]);
int main_fastCommunity(int argc, char* argv[]);
int main_McAN(int argc, char* argv[]);

int main(int argc, char* argv[]) {
    if (argc >= 2 && argv[1] && strcmp(argv[1], "vcf2mut") == 0)
        return main_vcf2mut(argc - 1, argv + 1);
    else if (argc >= 2 && argv[1] && strcmp(argv[1], "genDataset") == 0)
        return main_genDataset(argc - 1, argv + 1);
    else if (argc >= 2 && argv[1] && strcmp(argv[1], "siteMask") == 0)
        return main_siteMask(argc - 1, argv + 1);
    else if (argc >= 2 && argv[1] && strcmp(argv[1], "fastCommunity") == 0)
        return main_fastCommunity(argc - 1, argv + 1);
    else
        return main_McAN(argc, argv);
}
