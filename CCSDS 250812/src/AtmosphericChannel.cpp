// 수정된 AtmosphericChannel.cpp 파일
// OOK 전용 로그노말 채널 구현 - 비트별 포인팅 계수 적용
// ✅ 실제 AWGN 노이즈 추가됨

#define _USE_MATH_DEFINES
#include "AtmosphericChannel.h"
#include <cmath>
#include <random>
#include <iostream>
#include <vector>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>

AtmosphericChannel::AtmosphericChannel(float freq_THz, float elev_deg, float temp_C, 
                                     float press_hPa, float wind_mps, float station_m, float c0)
    : frequency_THz(freq_THz), elevation_angle(elev_deg * M_PI / 180.0), 
      temperature_C(temp_C), pressure_hPa(press_hPa), ground_wind_speed(wind_mps),
      station_height(station_m), C0(c0), gen(rd()),
      // 시간상관관계를 위한 초기화
      previous_log_amplitude(0.0f), is_first_call(true), 
      channel_update_interval_us(1.0f),
      // 검증 관련 변수 초기화
      verification_done(false), total_sum_coeff(0.0), total_sum_coeff_squared(0.0),
      total_count_coeff(0LL),  // long long으로 초기화
      total_min_coeff(std::numeric_limits<float>::max()), 
      total_max_coeff(0.0f) {
    
    // 파장 계산 (um)
    wavelength_um = 300.0 / freq_THz;
    
    // RMS 풍속 계산 (Eq. 5)
    rms_wind_speed = std::sqrt(ground_wind_speed * ground_wind_speed + 33.11 * ground_wind_speed + 36.31);
    
    // 데이터 레이트 설정 (100Mbps)
    float data_rate_mbps = 100.0f;
    data_rate_bps = data_rate_mbps * 1.0e6f;
    bit_time_ns = 1.0e9f / data_rate_bps;
    channel_update_interval_ns = channel_update_interval_us * 1000.0f;
    bits_per_channel_update = channel_update_interval_ns / bit_time_ns;
    
    // 계산된 값 출력 (디버깅용)
    std::cout << "Atmospheric Channel Initialization:" << std::endl;
    std::cout << "  wavelength: " << wavelength_um << " μm" << std::endl;
    std::cout << "  rms_wind_speed: " << rms_wind_speed << " m/s" << std::endl;
    std::cout << "  data_rate: " << data_rate_bps / 1.0e6f << " Mbps" << std::endl;
    std::cout << "  bit_time: " << bit_time_ns << " ns" << std::endl;
    std::cout << "  channel_update_interval: " << channel_update_interval_us << " μs" << std::endl;
    std::cout << "  bits_per_channel_update: " << bits_per_channel_update << " bits" << std::endl;
}

std::vector<float> AtmosphericChannel::applyTurbulenceOOK(const std::vector<bool>& ook_bits,
                                                         const std::vector<float>& pointing_coeffs, 
                                                         float coherence_time_ms, float snr_db, float c0) {
    
    // ✅ 비트별 포인팅 계수 크기 검증
    if (ook_bits.size() != pointing_coeffs.size()) {
        std::cerr << "❌ ERROR: Bit count mismatch!" << std::endl;
        std::cerr << "  OOK bits: " << ook_bits.size() << std::endl;
        std::cerr << "  Pointing coeffs: " << pointing_coeffs.size() << std::endl;
        return std::vector<float>();
    }
    
    // OU 프로세스 설정 (비트별로 적용)
    float increased_sigma2_lnE = 0.1f;
    float dt = bit_time_ns * 1e-9f;  // ✅ 1비트 시간 간격 (초 단위)
    float tau_c = coherence_time_ms * 1e-3f;        // 초 단위
    float alpha = 1.0f / tau_c;                     // 복원력 파라미터
    
    // OU 프로세스의 정확한 해석해 파라미터
    float decay_factor = std::exp(-alpha * dt);
    float ou_noise_variance = increased_sigma2_lnE * (1.0f - std::exp(-2.0f * alpha * dt));
    
    std::normal_distribution<float> ou_noise_dist(0.0f, std::sqrt(ou_noise_variance));
    
    if (!verification_done) {
        std::cout << "\n=== E[h²] 분산 기반 OOK 모델 + 실제 AWGN ===" << std::endl;
        std::cout << "  Input bits: " << ook_bits.size() << std::endl;
        std::cout << "  Pointing coefficients: " << pointing_coeffs.size() << " (1:1 mapping)" << std::endl;
        std::cout << "  Bit time interval: " << bit_time_ns << " ns" << std::endl;
        std::cout << "  OU process dt: " << dt * 1e9f << " ns" << std::endl;
        std::cout << "  Target SNR: " << snr_db << " dB" << std::endl;
    }
    
    float target_snr_linear = std::pow(10.0f, snr_db / 10.0f);
    
    // ✅ AWGN 노이즈 생성기 설정
    // SNR = Signal_Power / Noise_Power
    // 신호 전력을 1로 가정하면, Noise_Power = 1 / SNR
    float noise_power = 1.0f / target_snr_linear;
    std::normal_distribution<float> awgn_dist(0.0f, std::sqrt(noise_power));
    
    // LLR 값 저장할 벡터
    std::vector<float> llr_values(ook_bits.size());
    
    // ✅ 전체 채널 이득 제곱 통계를 위한 변수 추가
    static double total_sum_h_squared = 0.0;
    static long long total_count_h_squared = 0;
    
    // ✅ ★★★ 각 비트마다 개별 h_atmos 계산 ★★★
    for (size_t i = 0; i < ook_bits.size(); i++) {
        
        // 1. OU 프로세스로 대기 난류 계수 계산 (비트별)
        float current_log_amplitude;
        if (is_first_call) {
            std::normal_distribution<float> initial_dist(0.0f, std::sqrt(increased_sigma2_lnE));
            current_log_amplitude = initial_dist(gen);
            is_first_call = false;
            if (!verification_done) {
                std::cout << "  First bit: initialized OU log amplitude = " << current_log_amplitude << std::endl;
            }
        } else {
            float ou_noise = ou_noise_dist(gen);
            current_log_amplitude = decay_factor * previous_log_amplitude + ou_noise;
        }
        
        float h_atmos = std::exp(current_log_amplitude);  // 정규화 없음
        previous_log_amplitude = current_log_amplitude;
        
        // 2. 통계 수집 (h_atmos만)
        total_sum_coeff += static_cast<double>(h_atmos); 
        total_sum_coeff_squared += static_cast<double>(h_atmos) * static_cast<double>(h_atmos);
        total_count_coeff++;
        total_min_coeff = std::min(total_min_coeff, h_atmos);
        total_max_coeff = std::max(total_max_coeff, h_atmos);
        
        // 3. 포인팅 계수 적용
        float h_pointing = pointing_coeffs[i];
        float h_total = h_atmos * h_pointing;
        
        // ✅ 실제 AWGN이 추가된 OOK 수신 신호
        float received_signal;
        
        float awgn_sample = awgn_dist(gen);

        if (ook_bits[i]) {
            received_signal = h_total + awgn_sample;
        } else {
            received_signal = 0.0f + awgn_sample;  
        }

        
        // ✅ E[h²] 분산 기반 LLR 계산
        // 채널 변동성으로 인한 등가 노이즈 분산 계산
        // E[h²] = E[h_atmos²] × E[h_pointing²]
        float E_h_atmos_squared = std::exp(increased_sigma2_lnE);  // 이론값
        float E_h_pointing_squared = h_pointing * h_pointing;     // 현재 비트의 포인팅 계수 제곱
        float E_h_total_squared = E_h_atmos_squared * E_h_pointing_squared;
        
        // ✅ 실제 AWGN 분산 + 채널 변동성 분산을 합친 총 노이즈 분산
        // 총 노이즈 분산 = AWGN 분산 + 채널 변동성으로 인한 등가 분산
        float total_noise_var_1bit = noise_power + (E_h_total_squared - h_total*h_total);
        float total_noise_var_0bit = noise_power + E_h_total_squared * 0.2f;  // 0비트일 때는 작은 추가 분산
        
        
        // 로그 우도 계산 (수정된 LLR 계산식)
        float log_prob_1 = -(received_signal - h_total) * (received_signal - h_total) / 
                          (2.0f * total_noise_var_1bit) - 0.5f * std::log(2.0f * M_PI * total_noise_var_1bit);
        
        float log_prob_0 = -(received_signal * received_signal) / 
                          (2.0f * total_noise_var_0bit) - 0.5f * std::log(2.0f * M_PI * total_noise_var_0bit);
        
        float llr = log_prob_0 - log_prob_1;  // 기본 LLR
        float linear_snr = std::pow(10.0f, snr_db / 10.0f);
        
        llr_values[i] = llr;
        
        // ✅ 디버깅 출력
        if (!verification_done && i < 10) {
            std::cout << "    Bit " << i << ": h_atmos=" << std::fixed << std::setprecision(4) << h_atmos 
                      << ", h_pointing=" << std::fixed << std::setprecision(6) << h_pointing
                      << ", h_total=" << std::fixed << std::setprecision(4) << h_total 
                      << ", AWGN=" << std::fixed << std::setprecision(4) << awgn_sample
                      << ", received=" << std::fixed << std::setprecision(4) << received_signal
                      << ", noise_var_1bit=" << total_noise_var_1bit
                      << ", noise_var_0bit=" << total_noise_var_0bit
                      << ", LLR=" << std::fixed << std::setprecision(4) << llr
                      << ", bit=" << ook_bits[i] << std::endl;
        }
    }

    return llr_values;
}

void AtmosphericChannel::performChannelVerification(float increased_sigma2_lnE) {
    if (total_count_coeff == 0) return;
    
    std::cout << "\n=== 대기 난류 게인 평균 검증 (h_atmos) ===" << std::endl;
    
    // ✅ double 정밀도로 계산
    double h_mean_simulation = total_sum_coeff / total_count_coeff;
    double h_mean_theory = 1.0;
    double mean_error = std::abs(h_mean_simulation - h_mean_theory);
    double mean_error_percent = mean_error / h_mean_theory * 100.0;
    
    std::cout << "  시뮬레이션 평균: E[h_atmos] = " << std::fixed << std::setprecision(6) << h_mean_simulation << std::endl;
    std::cout << "  이론적 평균:     E[h_atmos] = " << std::fixed << std::setprecision(6) << h_mean_theory << std::endl;
    std::cout << "  오차:            " << std::fixed << std::setprecision(6) << mean_error 
              << " (" << std::fixed << std::setprecision(4) << mean_error_percent << "%)" << std::endl;
    
    // ✅ double 정밀도로 분산 계산
    double variance = (total_sum_coeff_squared / total_count_coeff) - (h_mean_simulation * h_mean_simulation);
    double h_var_theory = std::exp(increased_sigma2_lnE) - 1.0;
    double var_error = std::abs(variance - h_var_theory);
    double var_error_percent = var_error / h_var_theory * 100.0;
    
    std::cout << "\n=== 대기 난류 게인 분산 검증 (h_atmos) ===" << std::endl;
    std::cout << "  시뮬레이션 분산: Var[h_atmos] = " << std::fixed << std::setprecision(6) << variance << std::endl;
    std::cout << "  이론적 분산:     Var[h_atmos] = " << std::fixed << std::setprecision(6) << h_var_theory << std::endl;
    std::cout << "  오차:             " << std::fixed << std::setprecision(6) << var_error 
              << " (" << std::fixed << std::setprecision(4) << var_error_percent << "%)" << std::endl;
    
    // 검증 결과 요약
    std::cout << "\n=== 검증 결과 요약 (h_atmos) ===" << std::endl;
    if (mean_error_percent < 1.0) {
        std::cout << "  ✅ PASS: E[h_atmos] ≈ 1 (오차 < 1%)" << std::endl;
    } else if (mean_error_percent < 5.0) {
        std::cout << "  ⚠️  WARNING: E[h_atmos] 오차가 큼 (1% < 오차 < 5%)" << std::endl;
    } else {
        std::cout << "  ❌ FAIL: E[h_atmos] 오차가 너무 큼 (오차 > 5%)" << std::endl;
    }
}

std::vector<float> AtmosphericChannel::applyOnlyAWGN(const std::vector<float>& input_signal, float snr_db) {
    // Copy input signal
    std::vector<float> output_signal = input_signal;
    
    // Calculate noise power from SNR
    float target_snr_dB = (snr_db != 0.0f) ? snr_db : 3.0f;
    float noise_power = 1.0f / std::pow(10.0f, target_snr_dB / 10.0f);
    std::normal_distribution<float> noise_dist(0.0f, std::sqrt(noise_power));
    
    // Add AWGN noise
    for (auto& sample : output_signal) {
        sample += noise_dist(gen);
    }

    std::cout << "Applied AWGN only with SNR = " << snr_db << " dB" << std::endl;
    return output_signal;
}