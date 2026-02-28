//
// Created by lun on 5/18/21.
//
#include <stdbool.h>
//#include <hashmap.h>
#include "virus.h"
#include <string>
#include <unordered_map>

#ifndef HAPNET_V0_2_5_HASHMAP_ACC2LINE_H
#define HAPNET_V0_2_5_HASHMAP_ACC2LINE_H
struct Hashmap_acc2line{
    //HASHMAP(char, char) acc2line;
    std::unordered_map<std::string, std::string> acc2line;
};

struct Hashmap_acc2Date{
    //HASHMAP(char, struct Date) acc2date;
    std::unordered_map<std::string, struct Date> acc2date;
};

#endif //HAPNET_V0_2_5_HASHMAP_ACC2LINE_H
