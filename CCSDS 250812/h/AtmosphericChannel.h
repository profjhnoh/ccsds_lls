#ifndef ATMOSPHERIC_CHANNEL_H
#define ATMOSPHERIC_CHANNEL_H

#include <vector>
#include <random>

class AtmosphericChannel {
private:
    // 기본 멤버 변수
    float frequency_THz;
    float elevation_angle;
    float temperature_C;
    float pressure_hPa;
    float ground_wind_speed;
    float station_height;
    float C0;
    
    // 난수 관련 변수
    std::random_device rd;
    std::mt19937 gen;
    
    // 계산된 값
    float wavelength_um;
    float rms_wind_speed;
    float data_rate_bps;
    float bit_time_ns;
    float channel_update_interval_us;
    float channel_update_interval_ns;
    float bits_per_channel_update;
    float coherence_time_ns;
    
    // 시간 상관관계용 변수들
    float previous_log_amplitude;
    bool is_first_call;

    // 검증 관련 멤버 변수
    bool verification_done;
    double total_sum_coeff;
    double total_sum_coeff_squared;
    long long total_count_coeff;  // 카운터도 long long
    float total_min_coeff;
    float total_max_coeff;
    
    // 검증 함수 선언
    void performChannelVerification(float increased_sigma2_lnE);

public:
    // 기본 생성자
    AtmosphericChannel(float freq_THz, float elev_deg, float temp_C, 
                      float press_hPa, float wind_mps, float station_m, float c0);
    
    // OOK 전용 함수 
    std::vector<float> applyTurbulenceOOK(const std::vector<bool>& ook_bits,           // 원본 비트 (0/1)
                                         const std::vector<float>& pointing_coeffs,   // 포인팅 계수
                                         float coherence_time_ms, float snr_db, float c0);
    
    // 기타 유틸리티 함수들
    std::vector<float> applyOnlyAWGN(const std::vector<float>& input_signal, float snr_db);

    double getEmpiricalEHAtmosSquared() const {
        return (total_count_coeff > 0) ? (total_sum_coeff_squared / total_count_coeff) : 0.0;
    }
    
    double getTheoreticalEHAtmosSquared() const {
        return std::exp(2.0 * 0.1);  // exp(2σ²), σ²=0.1
    }
    
    long long getSampleCount() const {
        return total_count_coeff;
    }
};

#endif // ATMOSPHERIC_CHANNEL_H