#include <cstdint>  // uint8_t 정의를 위해
#include <vector>   // std::vector 정의를 위해
#ifndef ccsdsO3KReceiver_H
#define ccsdsO3KReceiver_H


// 네임스페이스 추가
using namespace std;

vector<uint8_t> DecodeSoft(const std::vector<float>& softBits,float snr_db);

#endif // DECODER_H