#define _USE_MATH_DEFINES
#include "PointingError.h"
#include <iostream>
#include <algorithm>
#include <iomanip>

PointingError::PointingError(float theta_FWHM_urad, float sigma_r_arcsec, float coherence_time_ms)
    : x_previous(0.0f), y_previous(0.0f), first_sample(true), gen(rd()), gauss_dist(0.0f, 1.0f) {
    
    // ✅ MATLAB 기준 빔 파라미터 계산
    const float urad_to_rad = 1e-6f;
    const float arcsec_to_rad = M_PI / (180.0f * 3600.0f);
    
    // ✅ MATLAB: theta_FWHM = 113e-6
    theta_FWHM = theta_FWHM_urad * urad_to_rad;  // 113 μrad → rad
    theta_e2 = theta_FWHM / std::sqrt(std::log(2.0f) / 2.0f);  // MATLAB과 동일
    omega_0 = theta_e2 / 2.0f;  // 빔 반지름
    
    // 포인팅 지터 (1 arcsec 고정)
    sigma_r = sigma_r_arcsec * arcsec_to_rad;  // arcsec → rad
    
    // ✅ AR(1) 계수 계산 (MATLAB과 정확히 동일)
    float fs = 100e6f;                       // 100 MHz (MATLAB과 동일)
    float Tc = 1e-3f;                        // 1ms (MATLAB과 동일)  
    rho = std::exp(-1.0f / (fs * Tc));       // MATLAB: exp(-1 / (fs * Tc))
    
    // ✅ β 파라미터 계산 및 저장
    beta = std::pow(omega_0 / (2.0f * sigma_r), 2);
    
    printInfo();
}

// ✅ 포인팅 강도 계산: I = exp(-2r²/ω₀²) (MATLAB과 동일)
float PointingError::calculateIntensity(float r) const {
    return std::exp(-2.0f * r * r / (omega_0 * omega_0));
}

std::vector<float> PointingError::generateFading(int num_samples, float coherence_time_ms, float dt_ms) {
    std::vector<float> intensity_values(num_samples);
    
    // ✅ MATLAB 기준 AR(1) 파라미터 (고정값 사용)
    float fs = 100e6f;                       // 100 MHz
    float Tc = 1e-3f;                        // 1ms 
    rho = std::exp(-1.0f / (fs * Tc));       // ≈ 0.99999
    
    // ✅ MATLAB 필터 계수: sigma_r * sqrt(1 - rho^2)
    float filter_coeff = sigma_r * std::sqrt(1.0f - rho * rho);
    
    std::cout << "Generating " << num_samples << " pointing fading samples (BITWISE - MATLAB-based)..." << std::endl;
    std::cout << "  θFWHM: " << (theta_FWHM * 1e6) << " μrad (MATLAB: 113)" << std::endl;
    std::cout << "  ω₀ (beam radius): " << (omega_0 * 1e6) << " μrad" << std::endl;
    std::cout << "  σᵣ (pointing jitter): " << (sigma_r * 206265) << " arcsec" << std::endl;
    std::cout << "  AR(1) coefficient ρ: " << rho << std::endl;
    std::cout << "  ✅ BITWISE MODE: Generating one coefficient per bit!" << std::endl;
    
    // ✅ 진행률 표시 (많은 샘플 생성 시)
    int progress_interval = std::max(1, num_samples / 10);  // 10% 간격으로 표시
    
    for (int i = 0; i < num_samples; i++) {
        float x_current, y_current;
        
        if (first_sample) {
            // ✅ MATLAB 필터 초기화: sigma_r * sqrt(1 - rho^2) * randn
            x_current = filter_coeff * gauss_dist(gen);
            y_current = filter_coeff * gauss_dist(gen);
            first_sample = false;
        } else {
            // ✅ MATLAB AR(1) 필터: X[n] = rho*X[n-1] + filter_coeff*w[n]
            x_current = rho * x_previous + filter_coeff * gauss_dist(gen);
            y_current = rho * y_previous + filter_coeff * gauss_dist(gen);
        }
        
        // 이전 값 저장
        x_previous = x_current;
        y_previous = y_current;
        
        // ✅ 레이레이 분포: r = sqrt(X² + Y²) (MATLAB과 동일)
        float r = std::sqrt(x_current * x_current + y_current * y_current);
        
        // ✅ 포인팅 강도: I = exp(-2r²/ω₀²) (MATLAB과 동일)
        intensity_values[i] = calculateIntensity(r);
        
        // 처음 5개 샘플 디버깅
        if (i < 5) {
            std::cout << "    Sample " << i << ": X=" << (x_current * 206265) << "\", Y=" << (y_current * 206265) 
                      << "\", r=" << (r * 206265) << "\", I=" << intensity_values[i] << std::endl;
        }
        
        // ✅ 진행률 표시 (큰 데이터 생성 시)
        if (num_samples > 100000 && i % progress_interval == 0 && i > 0) {
            float progress = static_cast<float>(i) / num_samples * 100.0f;
            
            auto original_precision = std::cout.precision();
            std::cout << "    Progress: " << std::fixed << std::setprecision(1) << progress << "% (" 
                      << i << "/" << num_samples << " samples)";
            std::cout.precision(original_precision);
            std::cout.unsetf(std::ios::fixed);
            std::cout << std::endl;
        }
    }
    
    // ✅ ★★★ 정밀도 손실 방지: double로 계산 ★★★
    double sum_I = 0.0;  // double 사용!
    double sum_I_squared = 0.0;
    float min_I = intensity_values[0];
    float max_I = intensity_values[0];
    
    // Kahan summation algorithm로 정확한 합산
    double c = 0.0;  // 보정 항
    for (float I : intensity_values) {
        // min/max 업데이트
        if (I < min_I) min_I = I;
        if (I > max_I) max_I = I;
        
        // Kahan summation for mean
        double y = static_cast<double>(I) - c;
        double t = sum_I + y;
        c = (t - sum_I) - y;
        sum_I = t;
        
        // 분산용 제곱합
        sum_I_squared += static_cast<double>(I) * I;
    }
    
    // ✅ 정확한 평균 및 분산 계산
    double mean_I = sum_I / num_samples;
    double var_I = (sum_I_squared / num_samples) - (mean_I * mean_I);
    
    std::cout << "  Pointing intensity results (BITWISE - HIGH PRECISION):" << std::endl;
    std::cout << "    Total samples: " << num_samples << " (one per bit)" << std::endl;
    std::cout << "    I range: [" << min_I << ", " << max_I << "]" << std::endl;
    std::cout << "    I mean: " << std::fixed << std::setprecision(6) << mean_I << std::endl;
    std::cout << "    I variance: " << std::fixed << std::setprecision(6) << var_I << std::endl;
    std::cout << "    I std dev: " << std::fixed << std::setprecision(6) << std::sqrt(var_I) << std::endl;
    
    // ✅ β 파라미터 계산 (MATLAB과 동일)
    float beta = std::pow(omega_0 / (2.0f * sigma_r), 2);
    std::cout << "    β parameter: " << beta << std::endl;
    std::cout << "    Expected I range: ~[0.8, 1.0] for β=" << beta << std::endl;
    
    // ✅ AR 상관관계 확인 (처음 1000개 샘플만, double 정밀도)
    if (num_samples >= 2) {
        int check_samples = std::min(1000, num_samples - 1);
        double autocorr_sum = 0.0;
        double var_sum = 0.0;
        
        for (int i = 0; i < check_samples; i++) {
            double dev_i = static_cast<double>(intensity_values[i]) - mean_I;
            double dev_i1 = static_cast<double>(intensity_values[i+1]) - mean_I;
            autocorr_sum += dev_i * dev_i1;
            var_sum += dev_i * dev_i;
        }
        
        double autocorr_1 = (var_sum > 0) ? (autocorr_sum / var_sum) : 0.0;
        std::cout << "    Lag-1 autocorrelation: " << std::fixed << std::setprecision(6) 
                  << autocorr_1 << " (expected: ~" << rho << ")" << std::endl;
    }
    
    // precision 복원
    std::cout << std::setprecision(6);
    std::cout.unsetf(std::ios::fixed);
    
    // ✅ E[I²] 계산 및 이론값과 비교
    double sum_I_squared_precise = 0.0;
    for (float intensity : intensity_values) {
        sum_I_squared_precise += static_cast<double>(intensity * intensity);
    }
    double empirical_E_I_squared = sum_I_squared_precise / num_samples;
    
    // β 파라미터 계산
    double theoretical_E_I_squared = (beta) / (beta + 2.0);
    
    std::cout << "\n=== 포인팅 오차 E[I²] 검증 ===" << std::endl;
    std::cout << "    실측 E[I²]: " << std::fixed << std::setprecision(6) 
              << empirical_E_I_squared << std::endl;
    std::cout << "    이론 E[I²]: " << std::fixed << std::setprecision(6) 
              << theoretical_E_I_squared << " = β/(β+2)" << std::endl;
    std::cout << "    β parameter: " << beta << std::endl;
    
    return intensity_values;
}

void PointingError::reset() {
    x_previous = 0.0f;
    y_previous = 0.0f;
    first_sample = true;
    std::cout << "PointingError reset: AR state cleared for next iteration" << std::endl;
}

void PointingError::printInfo() const {
    std::cout << "\n===== PointingError Parameters (BITWISE MATLAB-based) =====" << std::endl;
    std::cout << "  θFWHM: " << (theta_FWHM * 1e6) << " μrad (MATLAB: 113)" << std::endl;
    std::cout << "  θe^-2: " << (theta_e2 * 1e6) << " μrad" << std::endl;
    std::cout << "  ω₀ (beam radius): " << (omega_0 * 1e6) << " μrad" << std::endl;
    std::cout << "  σᵣ (pointing jitter): " << (sigma_r * 206265) << " arcsec" << std::endl;
    std::cout << "  Model: I(t) = exp(-2r²/ω₀²), r ~ AR(1) Rayleigh (MATLAB filter)" << std::endl;
    std::cout << "  MODE: Each bit gets individual pointing coefficient" << std::endl;
    float beta = std::pow(omega_0 / (2.0f * sigma_r), 2);
    std::cout << "  β = (ω₀/2σᵣ)²: " << beta << std::endl;
}