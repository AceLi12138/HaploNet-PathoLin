//
// Created by lun on 5/18/21.
//

#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
//#include <hashmap.h>
#include <string.h>
#include "Hashmap_acc2line.h"

extern "C" {
    bool chomp(char *str);
    char* strip(char* str);
    void extractDateFromMetaLine(const char *line, struct Date *pDate);
    char *strSep(char **stringp, const char *delim);
    int getLine(char **lineptr, size_t *n, FILE *stream, char delim);
    void readMeta_acc2line_hash(char *str_input, struct Hashmap_acc2line *hash);
    void readMeta_acc2Date_hash(char *str_input, struct Hashmap_acc2Date *hash);
}

void readMeta_acc2line_hash(char *str_input, struct Hashmap_acc2line *hash){
    //hashmap_init(&(hash->acc2line), hashmap_hash_string, strcmp);
    FILE *fpin = fopen(str_input, "r");
    if(NULL == fpin){
        fprintf(stderr, "could not open file:\n%s\n", str_input);
        exit(1);
    }
    char *line = NULL;
    size_t len = 0;
    int read;

    int indexOfline = 0;//from 0
    while ((read = getLine(&line, &len, fpin, '\n')) != -1) {//read line by line
        chomp(line);
        int columnIndex = 0; //column index starting from 0
        char *r = line;
        std::string lineCopy = line;
        //char *lineCopy = (char *)malloc(sizeof(char) * (strlen(line) + 1));
        //strncpy(lineCopy, line, strlen(line) + 1);
        for (char *token1 = strSep(&r, "\t"); token1 != NULL; token1 = strSep(&r, "\t")) {
            token1 = strip(token1);
            if (1 == columnIndex) { //2ed column, acc
                hash->acc2line.emplace(token1, std::move(lineCopy));
                //char *token1Copy = (char *)malloc(sizeof(char) * (strlen(token1) + 1));
                //strncpy(token1Copy, token1, strlen(token1) + 1);
                //hashmap_put(&(hash->acc2line), token1Copy, lineCopy);
            }
            columnIndex ++;
        }
        indexOfline ++;
    }
    //close
    fclose(fpin);
    fpin = NULL;
}


void readMeta_acc2Date_hash(char *str_input, struct Hashmap_acc2Date *hash){
    //hashmap_init(&(hash->acc2date), hashmap_hash_string, strcmp);
    struct Hashmap_acc2line acc2Meta;
    readMeta_acc2line_hash(str_input, &acc2Meta);
    struct Date StructDate;
    //const char *acc;
    //char *line;
    //hashmap_foreach(acc, line, &(acc2Meta.acc2line)) {
    for (auto& elem : acc2Meta.acc2line) {
        extractDateFromMetaLine(elem.second.c_str(), &StructDate);
        hash->acc2date.emplace(elem.first, StructDate);
        //char *accCp = (char *)malloc(sizeof(char)*(strlen(acc)+1));
        //strcpy(accCp, acc);
        //struct Date *DateCp = (struct Date *)malloc(sizeof(struct Date));
        //*DateCp = StructDate;
        //hashmap_put(&(hash->acc2date), accCp, DateCp);
    }
    //free acc2Meta
    //hashmap_foreach(acc, line, &(acc2Meta.acc2line)) {
    //    free((char*)acc);
    //    acc = NULL;
    //    free(line);
    //    line = NULL;
    //}
    //hashmap_cleanup(&(acc2Meta.acc2line));
}

