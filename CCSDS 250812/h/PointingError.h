#ifndef POINTING_ERROR_H
#define POINTING_ERROR_H

#include <vector>
#include <random>
#include <cmath>

class PointingError {
private:
    // ✅ OSIRIS4CUBE 기반 파라미터들
    float theta_FWHM;            // FWHM 빔 발산각 [rad]
    float theta_e2;              // e^-2 빔 발산각 [rad]  
    float omega_0;               // 빔 반지름 [rad]
    float sigma_r;               // 포인팅 지터 표준편차 [rad] - 1 arcsec 고정
    double beta;              // 포인팅 오차 β 파라미터
    
    // AR(1) 시간 상관관계
    float rho;                   // AR(1) 계수
    float x_previous, y_previous; // 이전 X, Y 값
    bool first_sample;
    
    // 난수 생성기
    std::random_device rd;
    std::mt19937 gen;
    std::normal_distribution<float> gauss_dist;
    
public:
    // ✅ MATLAB 기준 OSIRIS4CUBE 사양
    PointingError(float theta_FWHM_urad = 113.0f,     // ✅ 113 μrad (MATLAB과 일치)
                  float sigma_r_arcsec = 1.0f,        // 포인팅 지터 [arcsec] - 고정
                  float coherence_time_ms = 1.0f);    // coherence time [ms]
    
    // 메인 함수: 포인팅 페이딩 계수 벡터 생성
    std::vector<float> generateFading(int num_samples, float coherence_time_ms, float dt_ms);
    
    // ✅ 단일 I 값 계산: I = exp(-2r²/ω₀²)
    float calculateIntensity(float r) const;
    
    // 상태 리셋
    void reset();
    
    // 정보 출력
    void printInfo() const;
    
    // Getter 함수들
    float getBeamRadius() const { return omega_0 * 1e6; }      // μrad 단위
    float getPointingStd() const { return sigma_r * 206265; }  // arcsec 단위
    double getBeta() const { return beta; }                    // β 파라미터
    double getTheoreticalEHPointingSquared() const {
        return (beta) / (beta+2);  // E[h_p²] = (β) / (β+2)
    }   
};

#endif