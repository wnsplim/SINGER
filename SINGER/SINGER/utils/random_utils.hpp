//
//  random_utils.hpp
//  SINGER
//
//  Created by Yun Deng on 5/10/23.
//

#ifndef random_utils_hpp
#define random_utils_hpp

#pragma once
#include <stdio.h>
#include <random>
#include <chrono>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <atomic>

extern thread_local std::mt19937 random_engine;

struct Stopped {};

extern thread_local const std::atomic<bool> *stop_flag;

inline void check_stop() {
    if (stop_flag != nullptr and stop_flag->load(std::memory_order_relaxed)) {
        throw Stopped();
    }
}

double uniform_random();

long long binomial_random(long long n, double p);

std::string get_time();

#endif /* random_utils_hpp */
