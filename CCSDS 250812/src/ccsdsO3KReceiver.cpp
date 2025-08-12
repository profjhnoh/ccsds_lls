// ccsdsO3KReceiver.cpp
#include <iostream>
#include <vector>
#include <cmath>
#include <numeric>
#include <algorithm>
#include <fstream>
#include <string>
#include <limits>
#include "LdpcCode.h"
#include <omp.h>
#include <atomic>
#include <chrono>
#include <iomanip>
#include <sstream>

using namespace std;

// CCSDS O3K 수신기 설정
float rate_index = 0.5f;  
const int RepeatFactor = 1;
const int Intlv_N = 4096;
const int numSubFrames = 4;
const int N_L = RepeatFactor * Intlv_N / numSubFrames;

// 시간 형식 변환 함수
std::string formatTime(long seconds)
{
    int hrs = seconds / 3600;
    int mins = (seconds % 3600) / 60;
    int secs = seconds % 60;

    std::stringstream ss;
    if (hrs > 0) {
        ss << hrs << "h ";
    }
    if (mins > 0 || hrs > 0) {
        ss << mins << "m ";
    }
    ss << secs << "s";
    return ss.str();
}

// BPSK 변조/복조 클래스
class SimpleBPSK
{
private:
    const float _point_0 = 1.0;
    const float _point_1 = -1.0;

public:
    
};

vector<uint8_t> DecodeSoft(const std::vector<float> &softBits, float snr_db)
{
    size_t total_size = softBits.size();

    // ★ 1. 고정 벡터 크기 설정 (사용자 지정)
    int target_slices_per_vector = Intlv_N;  // 4096
    int slfm_size = 6144;
    int sslfm_size = 6144; 
    int bits_per_vector = (4 * slfm_size) + (4096 * 30720); // 125,853,696 bits per vector
    
    // 벡터 수 계산
    int num_vectors_estimated = total_size / bits_per_vector;
    
    cout << "=== Fixed Vector Processing ===" << endl;
    cout << "Total soft bits size: " << total_size << endl;
    cout << "Bits per vector: " << bits_per_vector << endl;
    cout << "Number of vectors: " << num_vectors_estimated << endl;

    // ★ 2. 입력 비트를 고정 크기로 분할
    vector<vector<float>> SLFOut_arrays(num_vectors_estimated);

    for (int vec_idx = 0; vec_idx < num_vectors_estimated; ++vec_idx) {
        size_t start_idx = (size_t)vec_idx * bits_per_vector;
        size_t end_idx;
        
        if (vec_idx == num_vectors_estimated - 1) {
            // 마지막 벡터는 남은 모든 비트
            end_idx = total_size;
        } else {
            // 일반 벡터는 고정 크기
            end_idx = start_idx + bits_per_vector;
        }
        
        vector<float> frame;
        frame.reserve(end_idx - start_idx);
        
        // 정확한 인덱스로 복사
        for (size_t i = start_idx; i < end_idx; ++i) {
            frame.push_back(softBits[i]);
        }
        
        SLFOut_arrays[vec_idx] = std::move(frame);
        cout << "SLFOut" << vec_idx + 1 << " size: " << SLFOut_arrays[vec_idx].size() << endl;
    }

    cout << "Vector splitting complete." << endl;

    // ★ 3. 각 벡터마다 De_SLF 작업 (SLFM/SSLFM 제거)
    vector<vector<float>> De_SLF_arrays(num_vectors_estimated);
    int subframe_size = 4096 * 30720; // 데이터 프레임 크기

    for (int vec_idx = 0; vec_idx < num_vectors_estimated; ++vec_idx) {
        cout << "Processing De_SLF for vector " << vec_idx + 1 << "/" << num_vectors_estimated << endl; 

        De_SLF_arrays[vec_idx].reserve(subframe_size);
        size_t cursor = 0;
        
        for (int sf = 0; sf < numSubFrames && cursor < SLFOut_arrays[vec_idx].size(); sf++) {
            // SLFM 또는 SSLFM 건너뛰기
            if (sf == 0) {
                cursor += slfm_size;  // SLFM 건너뛰기
            } else {
                cursor += sslfm_size; // SSLFM 건너뛰기
            }
            
            // SubFrame 데이터 복사 (4096 * 30720 / 4 = 31,457,280 per subframe)
            int data_per_subframe = (4096 * 30720) / numSubFrames;            
            for (int j = 0; j < data_per_subframe && cursor < SLFOut_arrays[vec_idx].size(); j++, cursor++) {
                De_SLF_arrays[vec_idx].push_back(SLFOut_arrays[vec_idx][cursor]);
            }
        }
        
        cout << "De_SLF" << vec_idx + 1 << " size: " << De_SLF_arrays[vec_idx].size() << endl;
    }

    cout << "SLFM/SSLFM removal complete." << endl;
    
    // SLFOut_arrays 메모리 해제
    vector<vector<float>>().swap(SLFOut_arrays);

    // ★ 4. PSEUDO-RANDOMIZER Sequence 생성
    vector<bool> PSEUDO_RANDOMIZER_SEQUENCE(30720);
    uint16_t LSFR_reg = 0x5a5b;
    for (int i = 0; i < 30720; ++i) {
        bool newbit = ((LSFR_reg >> 14) ^ LSFR_reg) & 0x0001;
        PSEUDO_RANDOMIZER_SEQUENCE[i] = LSFR_reg & 0x0001;
        LSFR_reg = ((LSFR_reg << 1) | newbit) & 0x7fff;
    }

    // 최대 크기 계산
    size_t max_de_slf_size = 0;
    for (int i = 0; i < num_vectors_estimated; ++i) {
        max_de_slf_size = max(max_de_slf_size, De_SLF_arrays[i].size());
    }
    
    vector<bool> Randomizer_repeat;
    int repeatCount = (max_de_slf_size + 30720 - 1) / 30720;
    Randomizer_repeat.reserve(repeatCount * 30720);
    for (int i = 0; i < repeatCount; ++i) {
        Randomizer_repeat.insert(Randomizer_repeat.end(), 
                               PSEUDO_RANDOMIZER_SEQUENCE.begin(), 
                               PSEUDO_RANDOMIZER_SEQUENCE.end());
    }

    cout << "DeRandomizer_repeat size: " << Randomizer_repeat.size() << endl;

    // ★ 5. 동적 Derandomization
    vector<vector<float>> De_rand_arrays(num_vectors_estimated);
    
    for (int vec_idx = 0; vec_idx < num_vectors_estimated; ++vec_idx) {
        De_rand_arrays[vec_idx].resize(De_SLF_arrays[vec_idx].size());
        
        for (size_t i = 0; i < De_SLF_arrays[vec_idx].size(); i++) {
            De_rand_arrays[vec_idx][i] = Randomizer_repeat[i % Randomizer_repeat.size()] ? 
                                        -De_SLF_arrays[vec_idx][i] : De_SLF_arrays[vec_idx][i];
        }
        
        cout << "De_rand" << vec_idx + 1 << " size: " << De_rand_arrays[vec_idx].size() << endl;
    }

    cout << "Derandomization Complete." << endl;
    
    // 메모리 해제
    vector<vector<float>>().swap(De_SLF_arrays);
    vector<bool>().swap(Randomizer_repeat);
    vector<bool>().swap(PSEUDO_RANDOMIZER_SEQUENCE);

    // ★ 6. 동적 Undo Repeat
    vector<vector<float>> UndoRepeat_arrays(num_vectors_estimated);
    
    for (int vec_idx = 0; vec_idx < num_vectors_estimated; ++vec_idx) {
        UndoRepeat_arrays[vec_idx].reserve(De_rand_arrays[vec_idx].size() / RepeatFactor);
        
        for (size_t i = 0; i < De_rand_arrays[vec_idx].size(); i += RepeatFactor) {
            float sum = 0.0f;
            int count = 0;

            for (int j = 0; j < RepeatFactor && (i + j) < De_rand_arrays[vec_idx].size(); j++) {
                sum += De_rand_arrays[vec_idx][i + j];
                count++;
            }

            if (count > 0) {
                UndoRepeat_arrays[vec_idx].push_back(sum / count);
            }
        }
        
        cout << "UndoRepeat" << vec_idx + 1 << " size: " << UndoRepeat_arrays[vec_idx].size() << endl;
    }

    cout << "Undo Repeat Complete." << endl;
    
    // 메모리 해제
    vector<vector<float>>().swap(De_rand_arrays);

    // ★ 코드레이트에 따라 슬라이스 크기 결정
    int slice_size;
    if (rate_index == 0.9f) {
        slice_size = 32256;
    } else {
        slice_size = 30720;
    }

    // ★ 7. 고정 Deinterleaving (무조건 4096 x 30720 또는 32256)
    vector<vector<vector<float>>> De_inter_arrays(num_vectors_estimated, 
                                                 vector<vector<float>>(4096, 
                                                 vector<float>(slice_size, 0.0f)));

    for (int vec_idx = 0; vec_idx < num_vectors_estimated; ++vec_idx) {
        // 4096 슬라이스 모두 처리
        for (int slice = 0; slice < 4096; ++slice) {
            for (int j = 0; j < slice_size; ++j) {
                // 송신기의 인터리빙 역과정
                int block_index = j / 128;
                int offset = j % 128;
                int undoRepeat_index = block_index * 4096 * 128 + slice * 128 + offset;

                if (undoRepeat_index < UndoRepeat_arrays[vec_idx].size()) {
                    De_inter_arrays[vec_idx][slice][j] = UndoRepeat_arrays[vec_idx][undoRepeat_index];
                } else {
                    De_inter_arrays[vec_idx][slice][j] = 0.0f; // 부족하면 0으로 패딩
                }
            }
        }
        cout << "De_inter" << vec_idx + 1 << " slices: 4096, bits per slice: " << slice_size << endl;
    }

    cout << "Deinterleaving Complete." << endl;
    
    // 메모리 해제
    vector<vector<float>>().swap(UndoRepeat_arrays);

    // ★ 8. 고정 Merging - 항상 12288 x 30720로 병합
    vector<vector<float>> MergedArray(num_vectors_estimated * 4096, vector<float>(slice_size));
    int merged_idx = 0;
    for (int vec_idx = 0; vec_idx < num_vectors_estimated; ++vec_idx) {
        for (int slice = 0; slice < 4096; ++slice) {
            for (int j = 0; j < slice_size; ++j) {
                MergedArray[merged_idx][j] = De_inter_arrays[vec_idx][slice][j];
            }
            merged_idx++;
        }
    }

    vector<vector<vector<float>>>().swap(De_inter_arrays);

    cout << "Merging Arrays Complete." << endl;
    cout << "MergedArray size: " << MergedArray.size() << "x" << (MergedArray.empty() ? 0 : MergedArray[0].size()) << endl;

    // ★ 9. De-puncturing 및 LDPC 디코딩
    int block_length;
    int puncturedBits;
    int infosize;

    if (rate_index == 0.9f) {
        block_length = 32256;
        puncturedBits = 1536;
        infosize = 27648;
    } else {
        block_length = 33280;
        puncturedBits = 2560;
        infosize = 15360;
    }

    cout << "== De-puncturing Start ==" << endl;
    cout << "Total codeword length: " << block_length << " bits" << endl;
    cout << "Punctured length: " << 30720 << " bits" << endl;

    // LDPC 디코딩을 위한 준비
    LdpcCode ldpcCode(block_length, infosize); 
    unsigned info_length = ldpcCode.get_info_length();
    ldpcCode.load_CCSDS_ldpc(block_length, rate_index);

    // 채널 SNR 추정
    float estimated_snr = snr_db;
    float linear_snr = pow(10.0, estimated_snr / 10.0);

    cout << "== LDPC Soft Decode Start ==" << endl;
    cout << "Decoding with SNR = " << snr_db << " dB..." << endl;
    cout << "Max iterations: 10" << endl;

    // BPSK 복조기 초기화
    SimpleBPSK modulator;

    // ★ 10. 병렬 LDPC 디코딩
    vector<vector<uint8_t>> LDPCdec(MergedArray.size());

    // 병렬화를 위한 작업 메모리
    int max_threads = omp_get_max_threads();
    std::vector<LdpcWorkMemory> work_memories(max_threads);

    for (int i = 0; i < max_threads; ++i) {
        work_memories[i].initialize(ldpcCode._M, ldpcCode._N, ldpcCode._row_mat);
    }

    std::atomic<int> processedBlocks(0);
    const int updateInterval = std::max(1, static_cast<int>(MergedArray.size() / 100));
    auto startTime = std::chrono::high_resolution_clock::now();

    #pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < MergedArray.size(); ++i) {
        int thread_id = omp_get_thread_num();
        vector<float> llr_values(block_length);

        // 펑처링된 비트에 대한 LLR 값은 0으로 설정
        for (size_t j = 0; j < puncturedBits; ++j) {
            llr_values[j] = 0.0;
        }
        
        vector<float> y(MergedArray[i].begin(), MergedArray[i].end());

        for (size_t j = 0; j < puncturedBits; ++j) {
            llr_values[j] = 0.0;
        }
        for (size_t j = 0; j < y.size() && (j + puncturedBits) < llr_values.size(); ++j) {
            llr_values[j + puncturedBits] = y[j];
        }

        // LDPC 디코딩
        vector<uint8_t> DecodedRow = ldpcCode.decode(llr_values, 10, true, &work_memories[thread_id]);

        // 정보 비트만 추출
        LDPCdec[i] = vector<uint8_t>(DecodedRow.begin(), DecodedRow.begin() + info_length);

        // 진행 상황 출력
        int currentProcessed = ++processedBlocks;

        #pragma omp critical
        {
            if (currentProcessed % updateInterval == 0 || currentProcessed == MergedArray.size()) {
                auto currentTime = std::chrono::high_resolution_clock::now();
                auto elapsedSecs = std::chrono::duration_cast<std::chrono::seconds>(
                                       currentTime - startTime).count();

                float progress = static_cast<float>(currentProcessed) / MergedArray.size();

                if (currentProcessed > 0 && progress > 0) {
                    int estimatedTotalSecs = static_cast<int>(elapsedSecs / progress);
                    int remainingSecs = estimatedTotalSecs - elapsedSecs;

                    int remainingHrs = remainingSecs / 3600;
                    int remainingMins = (remainingSecs % 3600) / 60;
                    int remainingSc = remainingSecs % 60;

                    std::cout << "Processed " << currentProcessed << " of " << MergedArray.size()
                              << " (" << std::fixed << std::setprecision(1) << (progress * 100.0) << "%) - "
                              << "Elapsed: " << formatTime(elapsedSecs) << ", Remaining: ";

                    if (remainingHrs > 0) std::cout << remainingHrs << "h ";
                    if (remainingMins > 0 || remainingHrs > 0) std::cout << remainingMins << "m ";
                    std::cout << remainingSc << "s - Thread " << omp_get_thread_num() << std::endl;
                } else {
                    std::cout << "Processed " << currentProcessed << " of " << MergedArray.size()
                              << " (" << std::fixed << std::setprecision(1) << (progress * 100.0) << "%) - "
                              << "Elapsed: " << formatTime(elapsedSecs) << " - Thread "
                              << omp_get_thread_num() << std::endl;
                }
            }
        }
    }

    // 메모리 해제
    vector<vector<float>>().swap(MergedArray);

    cout << endl << "LDPC Decoding Complete." << endl;
    cout << "LDPCdec size: " << LDPCdec.size() << "x" << (LDPCdec.empty() ? 0 : LDPCdec[0].size()) << endl;

    // ★ 11. De-Slicing
    vector<uint8_t> Desliced(LDPCdec.size() * info_length);

    for (int i = 0; i < LDPCdec.size(); i++) {
        for (int j = 0; j < info_length && j < LDPCdec[i].size(); j++) {
            Desliced[(i * info_length) + j] = LDPCdec[i][j];
        }
    }

    vector<vector<uint8_t>>().swap(LDPCdec);
    cout << "DeSlicing Complete." << endl;
    cout << "Desliced size: " << Desliced.size() << endl;

    // ★ 12. Detach zeros - 원래 데이터 크기로 복원
    int numTF = 240;
    int asmLength = 32;
    int bytesPerTF = 98304;
    int InputSize = bytesPerTF * 8 * numTF; // ASM 제외한 순수 데이터
    int P = infosize - (InputSize % infosize);
    if (P == infosize) P = 0;

    cout << "P: = " << P << endl;

    vector<uint8_t> Detach0(InputSize);
    for (int i = 0; i < InputSize && i < Desliced.size(); i++) {
        Detach0[i] = Desliced[i];
    }

    vector<uint8_t>().swap(Desliced);

    cout << "Detach zeros Complete." << endl;
    cout << "Final Output Size: " << Detach0.size() << " bits" << endl;
    
    cout << "=== Dynamic processing completed successfully! ===" << endl;
    cout << "Processed " << num_vectors_estimated << " vectors dynamically" << endl;

    return Detach0;
    return Detach0;}