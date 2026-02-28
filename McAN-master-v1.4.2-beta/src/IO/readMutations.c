//
// Created by lun on 3/4/21.
//
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>

#include "virus.h"
#include "indel.h"

bool chomp( char *str );
char* strip(char* str);
int find_string(char * str, char * substr);
void showMut(struct Mutation * mut, int numOfMut);
void virus_init(struct Virus * viruses, int numOfviruses);
typedef int(*Callback)(const char*, size_t, size_t, size_t, void*);
int vcf2mut(const char* vcfName, const char* mutName, Callback lineHandler, void* arg, const char* missingValue);

char *strSep(char **stringp, const char *delim)
{
    char *s;
    const char *spanp;
    int c, sc;
    char *tok;
    if ((s = *stringp) == NULL)
        return (NULL);
    for (tok = s;;) {
        c = *s++;
        spanp = delim;
        do {
            if ((sc = *spanp++) == c) {
                if (c == 0)
                    s = NULL;
                else
                    s[-1] = 0;
                *stringp = s;
                return (tok);
            }
        } while (sc != 0);
    }
    /* NOTREACHED */
}

int getLine(char **lineptr, size_t *n, FILE *stream, char delim) {
    if (!lineptr || !n || !stream)
        return -1;

    int c, isOK = 1;
    char* buf = *lineptr;
    char* ptr = NULL;
    size_t i = 0;
    size_t size = *n;
    size_t defaultSize = 1024;
    size_t mask = ~((size_t)(-1) >> 1);

    if (!buf) {
        size = defaultSize;
        buf = (char *)malloc(sizeof(char) * size);
        if (!buf)
            return -1;
        *n = size;
        *lineptr = buf;
    }
    else if (*n == 0)
        return -1;

    while ((c = fgetc(stream)) != delim && c != EOF) {
        if (i >= size - 1) {
            if (size & mask) {
                isOK = 0;
                break;
            }
            size <<= 1;
            ptr = (char *)realloc(buf, sizeof(char) * size);
            if (!ptr) {
                isOK = 0;
                break;
            }
            buf = ptr;
            *n = size;
            *lineptr = buf;
        }
        buf[i++] = (char)c;
    }
    buf[i] = 0;

    if (ferror(stream) || feof(stream) || !isOK)
        return -1;
    else
        return (int)i;
}

//#define DEBUG
void readNumOfVirusesFromMut(const char * fin, int * numOfViruses){
    //char * fin: mutation file
    //int * numOfViruses: number of viruses in mutation file

    FILE * fpin = fopen(fin, "r");
    if (NULL == fpin){
        fprintf(stderr, "could not open file:\n%s\n", fin);
        exit(EXIT_FAILURE);
    }

    char *line = NULL;
    size_t len = 0;
    int read;
    int indexOfline = 0;//from 0

    while ((read = getLine(&line, &len, fpin, '\n')) != -1) {//read line by line
        chomp(line);
        indexOfline ++;
    }
    *numOfViruses = indexOfline;

    //close
    fclose(fpin);
    fpin = NULL;

    free(line);
    line = NULL;

#ifdef DEBUG
    printf("\n###READ NUMBER OF VIRUSES START###\n");
    printf("numOfViruses = %d\n", *numOfViruses);
    printf("###READ NUMBER OF VIRUSES END###\n");
#endif
}

void readMutaionsFromLine(char* line, int indexOfline, bool * mutKeep, int maxLengthOfSeq, struct Virus * viruses, struct Mutation * tmpMut) {
        char *ptr1 = line;
        int columnIndex = 0; //column index starting from 0
        for( char * token1 = strSep(&ptr1, "\t"); token1!=NULL ; token1 = strSep(&ptr1, "\t") ) {
#ifdef DEBUG
            printf("%d, %s\n", columnIndex, token1);
#endif
            token1 = strip(token1);
            if (token1[0] == '*' && token1[1] == 0)
                token1[0] = 0;

            if(0 == columnIndex){//1st column, virus strain name
                viruses[indexOfline].name = (char *)malloc(sizeof(char) * (1+ strlen(token1)));
                strcpy(viruses[indexOfline].name, token1);
            }
            else if(1 == columnIndex){//2ed column, accession ID
                viruses[indexOfline].acc = (char *)malloc(sizeof(char) * (1+ strlen(token1)));
                strcpy(viruses[indexOfline].acc, token1);
            }
            else if(2 == columnIndex){//3ed column, mutations
                if (token1[0] == 0) continue;
                //int numOfSnps = find_string(token1, "(SNP:");
                //if(numOfSnps > 30000){
                //    printf("number of SNPs > 30000\n");
                //    exit(1);
                //}
                //if(numOfSnps > lenthOfTmpMut){
                //    free(tmpMut);
                //    lenthOfTmpMut = numOfSnps;
                //    tmpMut = (struct Mutation *)malloc(sizeof(struct Mutation)*(lenthOfTmpMut));
                //}
#ifdef DEBUG
                //printf("num of all SNPs = %d\n", numOfSnps);
#endif
                //read each mutation
                char *ptr2 = token1;
                int numOfFeasibleMut = 0;
                for( char * token2 = strSep(&ptr2, ";") ; token2!=NULL ; token2 = strSep(&ptr2, ";") ){
#ifdef DEBUG
                    //printf("%s\n", token2);
#endif
                    //int pos;
                    //char str_type[10];//SNP, Deletion, Insertion, Indel
                    //sscanf(token2, "%d(%9[^:]%*s", &pos, str_type);//example: 25452(SNP:C->T)
#ifdef DEBUG
                    //printf("pos = %d\n", pos);
                    //printf("type = %s\n", str_type);
#endif
                    //ignore pos not in mutKeep
                    //if(false == mutKeep[pos-1]){
#ifdef DEBUG
                        //printf("ignore. pose\n");
#endif
                    //    continue;
                    //}

                    //sscanf(token2, "%*[0-9](%*[^:]:%[^-]->%[^)])", str_ref, str_alt);
#ifdef DEBUG
                    //printf("\n%s\n%s\n%s\n", token2, str_ref, str_alt);
#endif

                    int n, pos, p[6] = { -1, -1, -1, -1, -1, -1 };
                    n = sscanf(token2, "%d(%n%*[^:]%n:%n%*[^-]%n->%n%*[^)]%n)", &pos, p, p + 1, p + 2, p + 3, p + 4, p + 5);//example: 25452(SNP:C->T)

                    if (n != 1 || p[0] == -1 || p[1] == -1 || p[2] == -1 || p[3] == -1 || p[4] == -1 || p[5] == -1)
                        continue;

                    //ignore pos not in mutKeep
                    if(pos < 1 || pos > maxLengthOfSeq || !mutKeep[pos-1]){
#ifdef DEBUG
                        //printf("ignore. pose\n");
#endif
                        continue;
                    }

                    char* str_type = token2 + p[0];
                    char* str_ref = token2 + p[2];
                    char* str_alt = token2 + p[4];
                    token2[p[1]] = 0;
                    token2[p[3]] = 0;
                    token2[p[5]] = 0;
                    size_t len_ref = p[3] - p[2];
                    size_t len_alt = p[5] - p[4];

#ifdef TEST_SPLIT_DELETION
                    if(0 == strcmp(str_type, "Deletion")){
                        //if(str_ref[0] == '-'){
                        if(str_alt[0] == '-'){
                            tmpMut[numOfFeasibleMut].ref = (char *)malloc(sizeof(char) * 2);
                            tmpMut[numOfFeasibleMut].ref[0] = str_ref[0];
                            tmpMut[numOfFeasibleMut].ref[1] = '\0';

                            tmpMut[numOfFeasibleMut].alt = (char *)malloc(sizeof(char) * 2);
                            tmpMut[numOfFeasibleMut].alt[0] = '-';
                            tmpMut[numOfFeasibleMut].alt[1] = '\0';

                            tmpMut[numOfFeasibleMut].pos = /*(short )*/pos;
                            tmpMut[numOfFeasibleMut].mutationType = INDEL_DELETION;
                            numOfFeasibleMut ++;
                        }
                        //for (int i = 1; i < strlen(str_ref); ++i) {
                        for (int i = 1; i < len_ref; ++i) {
                            tmpMut[numOfFeasibleMut].ref = (char *)malloc(sizeof(char) * 2);
                            tmpMut[numOfFeasibleMut].ref[0] = str_ref[i];
                            tmpMut[numOfFeasibleMut].ref[1] = '\0';

                            tmpMut[numOfFeasibleMut].alt = (char *)malloc(sizeof(char) * 2);
                            tmpMut[numOfFeasibleMut].alt[0] = '-';
                            tmpMut[numOfFeasibleMut].alt[1] = '\0';

                            tmpMut[numOfFeasibleMut].pos = /*(short )*/(pos+i);
                            tmpMut[numOfFeasibleMut].mutationType = INDEL_DELETION;
                            numOfFeasibleMut ++;
                        }

                    }
                    //else if( 0 == strcmp(str_type, "Insertion") ){
                    //    tmpMut[numOfFeasibleMut].ref = (char *)malloc(sizeof(char)*(1+strlen(str_ref)));
                    //    strncpy(tmpMut[numOfFeasibleMut].ref, str_ref, 1+strlen(str_ref));
                    //    tmpMut[numOfFeasibleMut].alt = (char *)malloc(sizeof(char)*(1+strlen(str_alt)));
                    //    strncpy(tmpMut[numOfFeasibleMut].alt, str_alt, 1+strlen(str_alt));
                    //    tmpMut[numOfFeasibleMut].pos = (short )pos;
                    //    tmpMut[numOfFeasibleMut].mutationType = INDEL_INSERTION;
                    //    numOfFeasibleMut ++;
                    //}
                    //else if( 0 == strcmp(str_type, "Indel") ){
                    //    tmpMut[numOfFeasibleMut].ref = (char *)malloc(sizeof(char)*(1+strlen(str_ref)));
                    //    strncpy(tmpMut[numOfFeasibleMut].ref, str_ref, 1+strlen(str_ref));
                    //    tmpMut[numOfFeasibleMut].alt = (char *)malloc(sizeof(char)*(1+strlen(str_alt)));
                    //    strncpy(tmpMut[numOfFeasibleMut].alt, str_alt, 1+strlen(str_alt));
                    //    tmpMut[numOfFeasibleMut].pos = (short )pos;
                    //    tmpMut[numOfFeasibleMut].mutationType = INDEL_INDEL;
                    //    numOfFeasibleMut ++;
                    //}
                    //else if( 0 == strcmp(str_type, "SNP") ){
                    //    tmpMut[numOfFeasibleMut].ref = (char *)malloc(sizeof(char)*(1+strlen(str_ref)));
                    //    strncpy(tmpMut[numOfFeasibleMut].ref, str_ref, 1+strlen(str_ref));
                    //    tmpMut[numOfFeasibleMut].alt = (char *)malloc(sizeof(char)*(1+strlen(str_alt)));
                    //    strncpy(tmpMut[numOfFeasibleMut].alt, str_alt, 1+strlen(str_alt));
                    //    tmpMut[numOfFeasibleMut].pos = (short )pos;
                    //    tmpMut[numOfFeasibleMut].mutationType = INDEL_SNP;
                    //    numOfFeasibleMut ++;
                    //}
                    else {
                        if (0 == strcmp(str_type, "Insertion"))
                            tmpMut[numOfFeasibleMut].mutationType = INDEL_INSERTION;
                        else if (0 == strcmp(str_type, "Indel"))
                            tmpMut[numOfFeasibleMut].mutationType = INDEL_INDEL;
                        else if (0 == strcmp(str_type, "SNP"))
                            tmpMut[numOfFeasibleMut].mutationType = INDEL_SNP;
                        else
                            continue;

                        tmpMut[numOfFeasibleMut].ref = (char *)malloc(sizeof(char)*(len_ref + 1));
                        memcpy(tmpMut[numOfFeasibleMut].ref, str_ref, sizeof(char)*(len_ref + 1));
                        tmpMut[numOfFeasibleMut].alt = (char *)malloc(sizeof(char)*(len_alt + 1));
                        memcpy(tmpMut[numOfFeasibleMut].alt, str_alt, sizeof(char)*(len_alt + 1));
                        tmpMut[numOfFeasibleMut].pos = pos;
                        numOfFeasibleMut ++;
                    }
#else
                    if (0 == strcmp(str_type, "Deletion"))
                        tmpMut[numOfFeasibleMut].mutationType = INDEL_DELETION;
                    else if (0 == strcmp(str_type, "Insertion"))
                        tmpMut[numOfFeasibleMut].mutationType = INDEL_INSERTION;
                    else if (0 == strcmp(str_type, "Indel"))
                        tmpMut[numOfFeasibleMut].mutationType = INDEL_INDEL;
                    else if (0 == strcmp(str_type, "SNP"))
                        tmpMut[numOfFeasibleMut].mutationType = INDEL_SNP;
                    else
                        continue;

                    tmpMut[numOfFeasibleMut].ref = (char *)malloc(sizeof(char)*(len_ref + 1));
                    memcpy(tmpMut[numOfFeasibleMut].ref, str_ref, sizeof(char)*(len_ref + 1));
                    tmpMut[numOfFeasibleMut].alt = (char *)malloc(sizeof(char)*(len_alt + 1));
                    memcpy(tmpMut[numOfFeasibleMut].alt, str_alt, sizeof(char)*(len_alt + 1));
                    tmpMut[numOfFeasibleMut].pos = pos;
                    numOfFeasibleMut ++;
#endif
                }

                //creat mutations
                viruses[indexOfline].numOfMut = numOfFeasibleMut;
                if( 0 == numOfFeasibleMut ){
                    viruses[indexOfline].mutations = NULL;
                }
                else{
                    viruses[indexOfline].mutations = (struct Mutation *)malloc(sizeof(struct Mutation) * numOfFeasibleMut);
                    if(NULL == viruses[indexOfline].mutations){
                        fprintf(stderr,"malloc failed\n");
                        exit(1);
                    }
                }

                for (int i = 0; i < numOfFeasibleMut; ++i) { //i: index of mutations
                    (viruses[indexOfline].mutations)[i].pos = tmpMut[i].pos;

                    //(viruses[indexOfline].mutations)[i].ref = (char *)malloc(sizeof(char) *(1+strlen(tmpMut[i].ref)));
                    //strncpy((viruses[indexOfline].mutations)[i].ref, tmpMut[i].ref, 1+strlen(tmpMut[i].ref));
                    //free(tmpMut[i].ref);
                    (viruses[indexOfline].mutations)[i].ref = tmpMut[i].ref;
                    tmpMut[i].ref = NULL;

                    //(viruses[indexOfline].mutations)[i].alt = (char *)malloc(sizeof(char) *(1+strlen(tmpMut[i].alt)));
                    //strncpy((viruses[indexOfline].mutations)[i].alt, tmpMut[i].alt, 1+strlen(tmpMut[i].alt));
                    //free(tmpMut[i].alt);
                    (viruses[indexOfline].mutations)[i].alt = tmpMut[i].alt;
                    tmpMut[i].alt = NULL;

                    (viruses[indexOfline].mutations)[i].mutationType = tmpMut[i].mutationType;
                }


#ifdef DEBUG
                //printf("num of feasible SNPs = %d\n", numOfFeasibleSnps);
                //showMut( viruses[indexOfline].mutations, viruses[indexOfline].numOfMut);
#endif
            }
            else{
                fprintf(stderr, "format of mutation file error!\n%s\ncolumnIndex = %d\nindexOfline = %d\nline = %s\n", token1, columnIndex, indexOfline, line);
                exit(1);
            }
            columnIndex ++;
        }
}

void readMutaions(const char * fin, bool * mutKeep, int maxLengthOfSeq, int maxNumOfMut, int numOfViruses, struct Virus * viruses){
    //int lenthOfTmpMut = 1000;
    //int lenthOfTmpMut = maxLengthOfSeq;
    struct Mutation * tmpMut = (struct Mutation *)malloc(sizeof(struct Mutation)*maxNumOfMut);
    //char *str_ref = (char *)malloc(sizeof(char)*maxLengthOfSeq);
    //char *str_alt = (char *)malloc(sizeof(char)*maxLengthOfSeq);

    FILE * fpin = fopen(fin, "r");
    if (NULL == fpin){
        fprintf(stderr, "could not open file:\n%s\n", fin);
        exit(EXIT_FAILURE);
    }

    char *line = NULL;
    size_t len = 0;
    int read;

    int indexOfline = 0;//from 0
    while ((read = getLine(&line, &len, fpin, '\n')) != -1) {//read line by line
        if(indexOfline >= numOfViruses){
            break;
        }
        chomp(line);
#ifdef DEBUG
        //printf("\n%zu\n", len);
        //printf("\n%s\n", line);
#endif
        readMutaionsFromLine(line, indexOfline, mutKeep, maxLengthOfSeq, viruses, tmpMut);
        indexOfline ++;
    }


    for (int i = 0; i < numOfViruses; ++i) {
        if(NULL == viruses[i].mutations){
            viruses[i].numOfMut = 0;
        }
    }
    //close
    fclose(fpin);
    fpin = NULL;

    //free
    free(tmpMut);
    tmpMut = NULL;

    //free(str_ref);
    //str_ref = NULL;

    //free(str_alt);
    //str_alt = NULL;

    free(line);
    line = NULL;

#ifdef DEBUG
    printf("\n###READ MUTATIONS START###\n");
    printf("i\tname\tacc\tnumOfSnps\n");
    for (int i = 0; i < numOfViruses; ++i) {
        printf("%d\t%s\t%s\t%d\n", i, viruses[i].name, viruses[i].acc, viruses[i].numOfMut);
        showMut( viruses[i].mutations, viruses[i].numOfMut);
    }
    printf("###READ MUTATIONS END###\n");
#endif
}

typedef struct {
    int numOfViruses;
    bool* mutKeep;
    int maxLengthOfSeq;
    struct Virus* viruses;
    struct Mutation* tmpMut;
} Args;

int lineHandler(const char* line, size_t len, size_t indexOfline, size_t numOfViruses, void* arg) {
    if (!line || !arg)
        return -1;
    Args* args = (Args*)arg;

    if (indexOfline == 0) {
        if ((size_t)args->numOfViruses > numOfViruses)
            args->numOfViruses = numOfViruses;

        if (args->numOfViruses <= 0 || args->viruses)
            return -1;

        args->viruses = (struct Virus *)malloc(sizeof(struct Virus)*(args->numOfViruses));
        if (args->viruses == NULL) {
            fprintf(stderr, "Memory allocation failed for viruses\n");
            return -1;
        }
        virus_init(args->viruses, args->numOfViruses);
    }

    if (indexOfline >= (size_t)args->numOfViruses)
        return 1;

    char* line_cp = (char*)malloc((len + 1) * sizeof(char));
    if (line_cp == NULL) {
        fprintf(stderr, "Memory allocation failed for line_cp\n");
        return -1;
    }
    memcpy(line_cp, line, len + 1);
    readMutaionsFromLine(line_cp, indexOfline, args->mutKeep, args->maxLengthOfSeq, args->viruses, args->tmpMut);
    free(line_cp);

    return 0;
}

void readVCF(const char* str_vcf, const char* str_mut, bool * mutKeep, int maxLengthOfSeq, int maxNumOfMut, int* numOfViruses, struct Virus ** viruses) {
    //int lenthOfTmpMut = 1000;
    //int lenthOfTmpMut = maxLengthOfSeq;
    struct Mutation * tmpMut = (struct Mutation *)malloc(sizeof(struct Mutation)*maxNumOfMut);
    //char *str_ref = (char *)malloc(sizeof(char)*maxLengthOfSeq);
    //char *str_alt = (char *)malloc(sizeof(char)*maxLengthOfSeq);

    Args args = { *numOfViruses, mutKeep, maxLengthOfSeq, NULL, tmpMut };
    if (vcf2mut(str_vcf, str_mut, lineHandler, (void*)&args, "*") < 0) {
        fprintf(stderr, "\nError: failed to convert VCF into mutation format.\n");
        exit(EXIT_FAILURE);
    }
    *numOfViruses = args.numOfViruses;
    *viruses = args.viruses;

    for (int i = 0; i < *numOfViruses; ++i) {
        if(NULL == (*viruses)[i].mutations){
            (*viruses)[i].numOfMut = 0;
        }
    }

    //free
    free(tmpMut);
    tmpMut = NULL;

    //free(str_ref);
    //str_ref = NULL;

    //free(str_alt);
    //str_alt = NULL;
}






