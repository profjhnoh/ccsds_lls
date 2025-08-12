#define _USE_MATH_DEFINES
#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <ctime>
#include <cstdlib>
#include <fstream>
#include <random>
#include "rv_generate.h"
#include "ccsdsO3KTransmitter.h"
#include "ccsdsO3KReceiver.h"
#include "LdpcCode.h"
#include "AtmosphericChannel.h"
#include "PointingError.h" 
#include <cstdint>
#include <iomanip>
#include <omp.h>
#include <chrono>

using namespace std;

// BER과 FER을 계산하는 함수
void calculateBerFer(const bool* original_data, const vector<uint8_t>& decoded_data, 
                    long long total_bits, long long frame_size, double& ber, double& fer) {
    long long bit_errors = 0;
    long long frame_errors = 0;
    long long total_frames = total_bits / frame_size;
    
    // 비트 오류 계산
    for (long long i = 0; i < min(total_bits, static_cast<long long>(decoded_data.size())); i++) {
        if (original_data[i] != (decoded_data[i] != 0)) {
            bit_errors++;
        }
    }
    
    // 프레임 오류 계산
    for (long long frame = 0; frame < total_frames && (frame + 1) * frame_size <= static_cast<long long>(decoded_data.size()); frame++) {
        bool frame_has_error = false;
        long long frame_start = frame * frame_size;
        
        for (long long j = 0; j < frame_size; j++) {
            long long bit_index = frame_start + j;
            if (bit_index < static_cast<long long>(decoded_data.size()) && original_data[bit_index] != (decoded_data[bit_index] != 0)) {
                frame_has_error = true;
                break;
            }
        }
        
        if (frame_has_error) {
            frame_errors++;
        }
    }
    
    ber = static_cast<double>(bit_errors) / total_bits;
    fer = static_cast<double>(frame_errors) / total_frames;
}

// 시뮬레이션 결과를 저장하는 구조체
struct SimulationResult {
    long long total_bits;
    long long bit_errors;
    long long total_frames;
    long long frame_errors;
    double ber;
    double fer;
    
    SimulationResult() : total_bits(0), bit_errors(0), total_frames(0), frame_errors(0), ber(0.0), fer(0.0) {}
};

bool * dataTF;
bool * txOut;

int main(int, char**) {
    // 난수 발생기 초기화
    srand(static_cast<unsigned int>(time(NULL)));
    
    // SNR 범위 설정
    std::vector<float> snr_values = {10};

    
    // 결과 저장 파일 열기 (난류 + 포인팅 오차만)
    std::ofstream results_file("snr_ber_fer_results_turbulence_pointing_ook_bitwise.csv");
    
    if (!results_file.is_open()) {
        std::cerr << "Error: Could not open results file" << std::endl;
        return 1;
    }
    
    // 헤더 작성 
    results_file << "SNR_dB,BER,FER,BitErrors,TotalBits,FrameErrors,TotalFrames,CoherenceTime_ms,Iterations,TotalTime_ms" << std::endl;
    
    // Configuration and Simulation Parameters
    int numTF        = 240;
    int numBytesInTF = 98304;
    float Coderate = 1.0 / 2.0;  
    int InfoSize; 
    int RepeatFactor;
    
    if (Coderate == 9.0 / 10.0) {
        InfoSize = 27648;
        RepeatFactor = 1;
    } else {
        InfoSize = 15360;
        RepeatFactor = 1;
    }

    int ASM[32] = {0,0,0,1,1,0,1,0,1,1,0,0,1,1,1,1,
                   1,1,1,1,1,1,0,0,0,0,0,1,1,1,0,1};

    int Intlv_N      = 4096; 
    int Intlv_K      = 128; 
    int numSubFrames = 4; 

    int L            = 30720;
    int N_L          = RepeatFactor*Intlv_N/numSubFrames;  
    int subFrameSize = 30720 * N_L;
    int syncFrameSize = 6144; 
    

    cout << "=== CCSDS O3K Simulation: OOK Turbulence + Pointing Error (Bitwise) ===" << endl;
    cout << "Code Rate: " << Coderate << " (" << (Coderate == 9.0/10.0 ? "9/10" : "1/2") << ")" << endl;
    cout << "Info Size: " << InfoSize << " bits" << endl;
    cout << "Repeat Factor: " << RepeatFactor << endl;
    cout << "Interleaver: " << Intlv_N << "x" << Intlv_K << endl;
    cout << "===========================================" << endl;

    // Initialize CCSDS O3K Transmitter
    ccsdsO3KTransmitter o3k_transmitter(numTF, numBytesInTF, InfoSize, RepeatFactor, ASM, Intlv_N, Intlv_K, numSubFrames);

    // 데이터 생성 파라미터
    int DATA_WIDTH = 512;
    long long TOTAL_BITS = static_cast<long long>(numBytesInTF) * 8 * numTF;
    int numSlices = static_cast<int>(TOTAL_BITS / InfoSize);
    // 필요한 벡터 수 계산 (Intlv_N 기준)
    int num_vectors_needed = (numSlices + Intlv_N - 1) / Intlv_N;
    int BURST_LENGTH = static_cast<int>(TOTAL_BITS / DATA_WIDTH);

    int inputSize  = static_cast<int>(TOTAL_BITS);
    long long outputSize = (long long)num_vectors_needed * (4 * subFrameSize + 4 * syncFrameSize);

    dataTF = new bool[inputSize];
    txOut  = new bool[outputSize];
    
    // 프레임 크기 설정 (FER 계산용)
    long long frame_size = InfoSize;  
    
    cout << "Generating random data..." << endl;
    for (int i = 0; i < BURST_LENGTH; i++) {
        for (int j = 0; j < (DATA_WIDTH / 8); j++) {
            int byte_index = i * (DATA_WIDTH / 8) + j;
            unsigned char byte_value = byte_index & 0xFF;
            
            for (int k = 0; k < 8; k++) {
                long long bit_index = static_cast<long long>(i) * DATA_WIDTH + j * 8 + k;
                
                if (bit_index < TOTAL_BITS) {
                    dataTF[bit_index] = ((byte_value >> k) & 1) != 0;
                }
            }
        }
        
        if (i % (BURST_LENGTH / 10) == 0) {
            cout << "Data generation: " << (i * 100 / BURST_LENGTH) << "% complete" << endl;
        } 
    }
    cout << "Data generation complete!" << endl;
    
    // 송신 처리
    cout << "Transmitting data..." << endl;
    int actualOutputSize = o3k_transmitter.GenerateO3Ksymbols(dataTF, txOut);
    cout << "Actual output size: " << actualOutputSize << endl;
    
    // ✅ txOut을 bool 벡터로 변환 (OOK 신호)
    std::vector<bool> txBitsOriginal(actualOutputSize);
    for (int i = 0; i < actualOutputSize; i++) {
        txBitsOriginal[i] = txOut[i];
    }
    cout << "Original bit vector size: " << txBitsOriginal.size() << endl;
    
    // 대기 채널 파라미터 설정
    float frequency_THz = 193.0;
    float elevation_deg = 40.0;
    float temperature_C = 15.0;
    float pressure_hPa = 1013.25;
    float wind_speed = 5.0;
    float station_height = 0.0;
    float c0 = 1.7e-14;

    // 데이터 레이트 관련 파라미터
    float data_rate_mbps = 100.0f;
    float data_rate_bps = data_rate_mbps * 1.0e6f;
    float bit_time_ns = 1.0e9f / data_rate_bps;  // 10ns per bit

    // dt_ms 제거 - 비트 단위로 직접 계산
    float target_time_ms = 1000.0; 
    int bits_in_target_time = static_cast<int>(target_time_ms * 1.0e6 / bit_time_ns);
    int iterations_needed = ceil(static_cast<float>(bits_in_target_time) / actualOutputSize);
    int coherence_time_ms = 1;  // Coherence time in ms

    cout << "Simulation parameters:" << endl;
    cout << "  Data rate: " << data_rate_mbps << " Mbps" << endl;
    cout << "  Bit time: " << bit_time_ns << " ns" << endl;
    cout << "  Coherence time: " << coherence_time_ms << " ms" << endl;

    // 시뮬레이션 결과 누적용 구조체 및 타이머 시작
    SimulationResult result;

    // 총 프레임 수 계산 (FER 계산용)
    long long total_frames = TOTAL_BITS / frame_size;
    cout << "  Required iterations: " << iterations_needed << endl;
    
    // ★★★ 수정: 객체들을 SNR 루프 밖에서 생성 (한 번만!) ★★★
    cout << "\n=== Creating channel objects (once) ===" << endl;

    AtmosphericChannel channel_turb(frequency_THz, elevation_deg, temperature_C, 
                                   pressure_hPa, wind_speed, station_height, c0);


    PointingError pointing_error(113.0f,  // θFWHM [μrad] 
                                    1.0f,    // σᵣ [arcsec] 
                                    coherence_time_ms);  
    
    // 각 SNR 값에 대해 시뮬레이션 수행
    for (const auto& snr_db : snr_values) {
        cout << "\n===== Running Turbulence + Pointing Error simulation for SNR = " << snr_db << " dB =====" << endl;
        
        // ✅ 각 SNR마다 새로운 result 생성 (이것만 남겨둠)
        SimulationResult result;
        auto total_start_time = std::chrono::high_resolution_clock::now();
        
        static bool final_verification_done = false;
        
        for (int iter = 0; iter < iterations_needed; iter++) {
            cout << "\nIteration " << (iter + 1) << "/" << iterations_needed << endl;
            cout << "  Coherence time: " << coherence_time_ms << " ms" << endl;
            
            pointing_error.reset();
            
            // ✅ 1단계: 포인팅 페이딩 계수 생성
            int total_bits = txBitsOriginal.size();
            cout << "  Generating " << total_bits << " pointing coefficients" << endl;
            
            float bit_time_ms = bit_time_ns * 1e-6f;
            std::vector<float> pointing_coeffs = pointing_error.generateFading(
                total_bits, coherence_time_ms, bit_time_ms);
            
            cout << "  Generated pointing coefficients: " << pointing_coeffs.size() << endl;
            
            // ✅ 2단계: OOK 채널 처리 먼저 실행 (통계 수집)
            std::vector<float> llr_values = channel_turb.applyTurbulenceOOK(
                txBitsOriginal, pointing_coeffs, coherence_time_ms, snr_db, c0);
            
            // ✅ 3단계: 첫 번째 반복에서만 검증 (이제 통계가 수집됨)
            if (!final_verification_done && snr_db == snr_values[0] && iter == 0) {
                
                // ✅ 이제 통계가 수집되었으므로 가져올 수 있음
                double empirical_E_ha_squared = channel_turb.getEmpiricalEHAtmosSquared();
                
                // ✅ 포인팅 계수 실측값
                double pointing_sum_squared = 0.0;
                for (float p : pointing_coeffs) {
                    pointing_sum_squared += static_cast<double>(p * p);
                }
                double empirical_E_hp_squared = pointing_sum_squared / pointing_coeffs.size();
                
                // ✅ 이론값들
                float increased_sigma2_lnE = 0.1f;
                //double theoretical_E_ha_squared = std::exp(increased_sigma2_lnE);  // ✅ exp(σ²)
                double theoretical_E_ha_squared = std::exp(2.0 * increased_sigma2_lnE);  // ✅ exp(2σ²)
                double beta_from_pointing = pointing_error.getBeta();
                double theoretical_E_hp_squared = pointing_error.getTheoreticalEHPointingSquared();
                
                // 전체 값들
                double theoretical_E_h_total_squared = theoretical_E_ha_squared * theoretical_E_hp_squared;
                double empirical_E_h_total_squared = empirical_E_ha_squared * empirical_E_hp_squared;
                
                std::cout << "\n=============================================" << std::endl;
                std::cout << "=== 최종 전체 채널 이득 제곱 검증 E[h²] ===" << std::endl;
                std::cout << "=============================================" << std::endl;
                
                std::cout << "\n--- 구성 요소별 검증 ---" << std::endl;
                std::cout << "  E[h_atmos²] 실측: " << std::fixed << std::setprecision(6) 
                          << empirical_E_ha_squared << std::endl;
                std::cout << "  E[h_atmos²] 이론: " << std::fixed << std::setprecision(6) 
                          << theoretical_E_ha_squared << " = exp(2X" << increased_sigma2_lnE << ")" << std::endl;
                
                std::cout << "  E[h_pointing²] 실측: " << std::fixed << std::setprecision(6) 
                          << empirical_E_hp_squared << std::endl;
                std::cout << "  E[h_pointing²] 이론: " << std::fixed << std::setprecision(6) 
                          << theoretical_E_hp_squared << " = β/(β+2)" << std::endl;
                std::cout << "  β parameter: " << beta_from_pointing << " (객체에서 가져옴)" << std::endl;
                
                std::cout << "\n--- 최종 전체 검증 ---" << std::endl;
                std::cout << "  E[h_total²] 실측: " << std::fixed << std::setprecision(6) 
                          << empirical_E_h_total_squared << std::endl;
                std::cout << "  E[h_total²] 이론: " << std::fixed << std::setprecision(6) 
                          << theoretical_E_h_total_squared << std::endl;
                
                double total_error_percent = std::abs(empirical_E_h_total_squared - theoretical_E_h_total_squared) 
                                           / theoretical_E_h_total_squared * 100.0;
                std::cout << "  전체 오차: " << std::fixed << std::setprecision(4) 
                          << total_error_percent << "%" << std::endl;
                
                final_verification_done = true;
            }
            
            // ✅ 4단계: 디코딩
            cout << "Decoding with OOK turbulence + pointing error, SNR = " << snr_db << " dB..." << endl;
            vector<uint8_t> decodedSignal = DecodeSoft(llr_values, snr_db);
            
            double iter_ber, iter_fer;
            calculateBerFer(dataTF, decodedSignal, TOTAL_BITS, frame_size, iter_ber, iter_fer);
            
            long long iter_bit_errors = static_cast<long long>(iter_ber * TOTAL_BITS);
            long long iter_frame_errors = static_cast<long long>(iter_fer * total_frames);
            
            // ✅ 이제 각 SNR마다 독립적으로 측정
            result.total_bits += TOTAL_BITS;
            result.bit_errors += iter_bit_errors;
            result.total_frames += total_frames;
            result.frame_errors += iter_frame_errors;
            
            result.ber = static_cast<double>(result.bit_errors) / result.total_bits;
            result.fer = static_cast<double>(result.frame_errors) / result.total_frames;
            
            cout << "Cumulative Results - BER: " << result.ber << ", FER: " << result.fer << endl;
        }
        
        auto total_end_time = std::chrono::high_resolution_clock::now();
        auto total_duration_ms = std::chrono::duration_cast<std::chrono::milliseconds>(total_end_time - total_start_time).count();
        
        cout << "\nFinal Results for SNR " << snr_db << " dB:" << endl;
        cout << "  Average BER: " << result.ber << endl;
        cout << "  Average FER: " << result.fer << endl;
        cout << "  Total simulation time: " << total_duration_ms << " ms" << endl;
        
        // CSV 파일에 결과 저장
        results_file << snr_db << "," << result.ber << "," << result.fer << "," 
                    << result.bit_errors << "," << result.total_bits << "," 
                    << result.frame_errors << "," << result.total_frames << ","
                    << coherence_time_ms << "," << iterations_needed << "," << total_duration_ms << endl;
    }
    
    // 결과 파일 닫기
    results_file.close();
    
    cout << "\nSimulation complete! Results saved to:" << endl;
    cout << "  snr_ber_fer_results_turbulence_pointing_ook_bitwise.csv" << endl;
    
    // 메모리 해제
    delete[] dataTF;
    delete[] txOut;
    
    return 0;
}
