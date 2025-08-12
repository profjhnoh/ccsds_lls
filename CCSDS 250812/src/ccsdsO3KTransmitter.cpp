#include "ccsdsO3KTransmitter.h"
#include "LdpcCode.h"
#include "generateGoldCode.h"
#include <fstream>
#include <algorithm>

ccsdsO3KTransmitter::ccsdsO3KTransmitter(int _numTF, int _numBytesInTF, int _InfoSize, int _RepeatFactor, int *_ASM, int _Intlv_N, int _Intlv_K, int _numSubFrames)
{
    numTF         = _numTF;       
    numBytesInTF  = _numBytesInTF;
    InfoSize      = _InfoSize;    
    RepeatFactor  = _RepeatFactor;
    ASM           = _ASM;         
    Intlv_N       = _Intlv_N;     
    Intlv_K       = _Intlv_K;     
    numSubFrames  = _numSubFrames; 
}

ccsdsO3KTransmitter::~ccsdsO3KTransmitter()
{
}

// 단계별 저장 함수
void save_binary(const std::vector<bool>& data, const std::string& filename) {
    std::ofstream out(filename);
    for (bool bit : data) out << bit;
    out.close();
}

void save_binary_2d(const std::vector<std::vector<bool>>& data, const std::string& filename) {
    std::ofstream out(filename);
    for (const auto& row : data) {
        for (bool bit : row) out << bit;
        out << '\n';
    }
    out.close();
}

// 벡터 reshape 함수
vector<bool> reshape(const vector<bool>& input, int rows, int cols) {
    vector<bool> output(rows * cols);
    
    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < cols; ++c) {
            output[r * cols + c] = input[c * rows + r];
        }
    }
    
    return output;
}

size_t ccsdsO3KTransmitter::GenerateO3Ksymbols(bool * InputBits, bool * OutputBits)
{   
    int inputsize = numBytesInTF * 8 * numTF;
    
    // 최종 출력 벡터
    vector<bool> BitOut;
    
    // 1. ASM 부착 (Attach ASM)
    cout << "1. ASM Attach Start" << endl;
    vector<bool> SMTF;
    SMTF.reserve(numBytesInTF * 8 * numTF);
    
    for (int k = 0; k < numTF; ++k) 
    {  
        for (int j = 0; j < numBytesInTF * 8; j++) 
        {
            SMTF.push_back(InputBits[j + k * numBytesInTF * 8]);
        }
    }

    cout << "ASM Attach Complete." << endl;
    cout << "SMTF Size: " << SMTF.size() << endl;

    // 2. 슬라이서 처리 (Slicer)
    cout << "2. Slicing Start" << endl;
    int SMTFSize = SMTF.size();
    int P = InfoSize - (SMTFSize % InfoSize);
    if (P == InfoSize) P = 0;
    
    cout << "P: " << P << endl;
    int slicerInSize = SMTFSize + P;

    vector<bool> SlicerIn(slicerInSize);
    for (int i = 0; i < SMTFSize; ++i)
        SlicerIn[i] = SMTF[i];
    for (int i = SMTFSize; i < slicerInSize; ++i)
        SlicerIn[i] = 0;
    
    vector<bool>().swap(SMTF);

    int numSlices = slicerInSize / InfoSize;
    cout << "Total Sliced: " << numSlices << endl;
    cout << "Slicing Complete" << endl;
    
    // 3. LDPC 인코딩 - 모든 슬라이스 처리
    cout << "3. LDPC Encoding Start" << endl;
    const int BATCH_SIZE = 2000;

    // 코드레이트 및 블록 길이 결정
    float rate_index;
    int block_length;

    if (InfoSize == 27648) {
        rate_index = 0.9f;
        block_length = 32256;
    } else if (InfoSize == 15360) {
        rate_index = 0.5f;
        block_length = 33280;
    }

    // ★ 핵심 수정: 모든 슬라이스를 처리할 수 있도록 크기 설정
    vector<vector<bool>> resizedPunchout(numSlices, vector<bool>(30720, 0)); 
    vector<vector<bool>> fullEncoded(numSlices, vector<bool>(block_length, 0));

    int processedSlices = 0;

    // 배치별로 처리
    for (int batch = 0; batch * BATCH_SIZE < numSlices; ++batch) {
        int startSlice = batch * BATCH_SIZE;
        int endSlice = min((batch + 1) * BATCH_SIZE, numSlices);
        
        cout << "Slice Batch " << batch + 1 << " In Progress (" 
            << startSlice << " ~ " << endSlice - 1 << ")" << endl;
        
        vector<vector<uint8_t>> SlicerOut(endSlice - startSlice, vector<uint8_t>(InfoSize));
        
        for (int i = startSlice; i < endSlice; i++) {
            for (int j = 0; j < InfoSize; j++) {
                SlicerOut[i - startSlice][j] = SlicerIn[i * InfoSize + j];
            }
        }
        
        {
            LdpcCode ldpcCode(block_length, InfoSize);
            ldpcCode.load_CCSDS_ldpc(block_length, rate_index);
            
            for (int i = 0; i < SlicerOut.size(); ++i) {
                if (i % 100 == 0) {
                    cout << "LDPC Encode in Progress: " << i + 1 << "/" << SlicerOut.size() 
                        << " (" << processedSlices + i + 1 << "/" << numSlices << ")" << endl;
                }
                
                vector<uint8_t> encodedRow;
                if (InfoSize == 27648) {
                    encodedRow = ldpcCode.encode910(SlicerOut[i]);
                } else {
                    encodedRow = ldpcCode.encode12(SlicerOut[i]);
                }
                
                // ★ 조건문 제거: 모든 슬라이스 처리
                int puncture_start = (InfoSize == 27648) ? 1536 : 2560;
                
                for (int j = 0; j < 30720; ++j) {
                    if (puncture_start + j < encodedRow.size()) {
                        resizedPunchout[processedSlices + i][j] = encodedRow[puncture_start + j] != 0;
                    }
                }
                
                for (int j = 0; j < block_length; ++j) {
                    fullEncoded[processedSlices + i][j] = encodedRow[j] != 0;
                }
                
                vector<uint8_t>().swap(encodedRow);
            }
            
            vector<vector<uint8_t>>().swap(SlicerOut);
        }
        
        processedSlices += (endSlice - startSlice);
        cout << "Batch " << batch + 1 << " LDPC Encoding Complete (Rate: " << rate_index << ")" << endl;
    }

    vector<bool>().swap(SlicerIn);
    cout << "LDPC Encoding/ Puncturing Complete (Code Rate: " << rate_index << ")" << endl;
    cout << "Punchout Size: " << resizedPunchout.size() << " x " << resizedPunchout[0].size() << endl;
   
    // 4. ★ 동적 벡터 분리
    int target_slices_per_vector = 4096;  
    int num_vectors_needed = (numSlices + target_slices_per_vector - 1) / target_slices_per_vector;
    
    cout << "Creating " << num_vectors_needed << " vectors, each " << target_slices_per_vector << " x 30720" << endl;
    
    vector<vector<vector<bool>>> punchout_arrays(num_vectors_needed, 
                                               vector<vector<bool>>(target_slices_per_vector, 
                                               vector<bool>(30720)));
    
    // 데이터 분배
    for (int i = 0; i < numSlices; ++i) {
        int vector_idx = i / target_slices_per_vector;
        int slice_idx = i % target_slices_per_vector;
        
        if (vector_idx < num_vectors_needed && slice_idx < target_slices_per_vector) {
            for (int j = 0; j < 30720; ++j) {
                punchout_arrays[vector_idx][slice_idx][j] = resizedPunchout[i][j];
            }
        }
    }
    
    vector<vector<bool>>().swap(resizedPunchout);
    
    for (int i = 0; i < num_vectors_needed; ++i) {
        cout << "Vector " << i+1 << " size: " << punchout_arrays[i].size() << " x " << punchout_arrays[i][0].size() << endl;
    }
    
    // 5. ★ 동적 인터리빙 - Intlv_N과 Intlv_K 사용
    cout << "5. Interleaving Start" << endl;
    vector<vector<bool>> intlv_arrays(num_vectors_needed, 
                                     vector<bool>(target_slices_per_vector * 30720));

    for (int vec_idx = 0; vec_idx < num_vectors_needed; ++vec_idx) {
        for (int i = 0; i < target_slices_per_vector * 30720; i++) {
            int row = (i / Intlv_K) % Intlv_N;  // Intlv_N 행으로 인터리빙
            int col_offset = (i / (target_slices_per_vector * Intlv_K)) * Intlv_K;  // Intlv_K 사용
            
            if (row < punchout_arrays[vec_idx].size() && 
                (i % Intlv_K + col_offset) < punchout_arrays[vec_idx][0].size()) {
                intlv_arrays[vec_idx][i] = punchout_arrays[vec_idx][row][i % Intlv_K + col_offset];
            }
        }
    }
    
    // punchout_arrays 메모리 해제
    vector<vector<vector<bool>>>().swap(punchout_arrays);
    
    cout << "Interleaving Complete." << endl;
    for (int i = 0; i < num_vectors_needed; ++i) {
        cout << "intlvVec" << i+1 << " Size: " << intlv_arrays[i].size() << endl;
    }

    // 6. ★ 동적 반복 (Repeat) - RepeatFactor 사용
    cout << "6. Repeat Start" << endl;
    cout << "RepeatFactor: " << RepeatFactor << endl;
    
    vector<vector<bool>> repeat_arrays(num_vectors_needed);
    for (int vec_idx = 0; vec_idx < num_vectors_needed; ++vec_idx) {
        repeat_arrays[vec_idx].resize(intlv_arrays[vec_idx].size() * RepeatFactor);
        
        for (int i = 0; i < intlv_arrays[vec_idx].size(); i++) {
            for (int j = 0; j < RepeatFactor; j++) {
                repeat_arrays[vec_idx][i * RepeatFactor + j] = intlv_arrays[vec_idx][i];
            }
        }
    }
    
    vector<vector<bool>>().swap(intlv_arrays);
    
    cout << "Repeat Complete." << endl;
    for (int i = 0; i < num_vectors_needed; ++i) {
        cout << "RepeatOut" << i+1 << " Size: " << repeat_arrays[i].size() << endl;
    }

    // 7. ★ 동적 의사 랜덤화
    cout << "7. Pseudo-Randomizing Start" << endl;
    
    // PSEUDO-RANDOMIZER Sequence 생성
    vector<bool> PSEUDO_RANDOMIZER_SEQUENCE(30720);
    uint16_t LSFR_reg = 0x5a5b;
    
    for (int i = 0; i < 30720; ++i) {
        bool newbit = ((LSFR_reg >> 14) ^ LSFR_reg) & 0x0001;
        PSEUDO_RANDOMIZER_SEQUENCE[i] = LSFR_reg & 0x0001;
        LSFR_reg = ((LSFR_reg << 1) | newbit) & 0x7fff;
    }
    
    // 시퀀스 확장
    vector<bool> Randomizer_repeat;
    int max_repeat_size = 0;
    for (int i = 0; i < num_vectors_needed; ++i) {
        max_repeat_size = max(max_repeat_size, (int)repeat_arrays[i].size());
    }
    int repeatCount = (max_repeat_size + 30720 - 1) / 30720;
    Randomizer_repeat.reserve(repeatCount * 30720);
    
    for (int i = 0; i < repeatCount; ++i) {
        Randomizer_repeat.insert(Randomizer_repeat.end(), 
                               PSEUDO_RANDOMIZER_SEQUENCE.begin(), 
                               PSEUDO_RANDOMIZER_SEQUENCE.end());
    }
    
    vector<bool>().swap(PSEUDO_RANDOMIZER_SEQUENCE);
    
    // 모든 벡터에 의사랜덤화 적용
    vector<vector<bool>> pseudo_arrays(num_vectors_needed);
    for (int vec_idx = 0; vec_idx < num_vectors_needed; ++vec_idx) {
        pseudo_arrays[vec_idx].resize(repeat_arrays[vec_idx].size());
        for (int i = 0; i < repeat_arrays[vec_idx].size(); ++i) {
            pseudo_arrays[vec_idx][i] = Randomizer_repeat[i % Randomizer_repeat.size()] ^ repeat_arrays[vec_idx][i];
        }
    }
    
    vector<vector<bool>>().swap(repeat_arrays);
    vector<bool>().swap(Randomizer_repeat);
    
    cout << "Pseudo-Randomizer Complete." << endl;
    for (int i = 0; i < num_vectors_needed; ++i) {
        cout << "PseudoOut" << i+1 << " Size: " << pseudo_arrays[i].size() << endl;
    }

    // 8. ★ 동적 동기화 레이어 프레이밍 (SLFM 처리)
    cout << "8. Synch Layer Framing Start" << endl;

    // 골드 코드 생성
    vector<bool> FSM(2048);
    generateGoldCode(2, FSM);

    vector<bool> IBS(2048);
    if (InfoSize == 27648) {
        generateGoldCode(130, IBS);
    } else {
        generateGoldCode(16, IBS);
    }

    vector<bool> IFS(2048);
    generateGoldCode(6, IFS);

    // SLFM 및 SSLFM 생성
    vector<bool> SLFM;
    SLFM.reserve(6144);
    for (const auto& value : FSM)
        SLFM.push_back(value != 0);
    for (const auto& value : IBS)
        SLFM.push_back(value != 0);
    for (const auto& value : IBS)
        SLFM.push_back(value != 0);

    vector<bool> SSLFM;
    SSLFM.reserve(6144);
    for (const auto& value : FSM)
        SSLFM.push_back(value != 0);
    for (const auto& value : IBS)
        SSLFM.push_back(value != 0);
    for (const auto& value : IFS)
        SSLFM.push_back(value != 0);

    cout << "SLFM Size: " << SLFM.size() << endl;
    cout << "SSLFM Size: " << SSLFM.size() << endl;

    // ★ 서브프레임 처리 - 각 벡터별로 명확하게 처리
    int subFrameSize = 30720 * (RepeatFactor * target_slices_per_vector / numSubFrames);
    cout << "SubFrame Size: " << subFrameSize << endl;
    cout << "Processing " << num_vectors_needed << " vectors..." << endl;

    // ★ 각 벡터별로 SLFOut 생성
    vector<vector<bool>> SLFOut_vectors(num_vectors_needed);

    for (int vec_idx = 0; vec_idx < num_vectors_needed; ++vec_idx) {
       
        // 현재 벡터의 SLFOut 초기화
        vector<bool> current_SLFOut;
        current_SLFOut.reserve(pseudo_arrays[vec_idx].size() + 4 * 6144); // 데이터 + 동기화 프레임
        
        // 서브프레임 0~3 처리 (numSubFrames 사용)
        for (int sf = 0; sf < numSubFrames; ++sf) {
           
            // 서브프레임 데이터 추출
            vector<bool> SubFrame(subFrameSize);
            int startIdx = sf * subFrameSize;
            
            for (int i = 0; i < subFrameSize && startIdx + i < pseudo_arrays[vec_idx].size(); i++) {
                SubFrame[i] = pseudo_arrays[vec_idx][startIdx + i];
            }
            
            // ★ SLFM/SSLFM 삽입
            if (sf == 0) {
                current_SLFOut.insert(current_SLFOut.end(), SLFM.begin(), SLFM.end());
            } else {
                current_SLFOut.insert(current_SLFOut.end(), SSLFM.begin(), SSLFM.end());
            }
            current_SLFOut.insert(current_SLFOut.end(), SubFrame.begin(), SubFrame.end());
            
            vector<bool>().swap(SubFrame);
            
        }
        
        // ★ 완성된 벡터 저장 및 크기 출력
        SLFOut_vectors[vec_idx] = std::move(current_SLFOut);    
        // 예상 크기와 비교
        int expected_size = (4 * 6144) + (4 * subFrameSize);
        cout << endl;
    }

    // ★ 모든 SLFOut을 BitOut에 순차 병합
    for (int vec_idx = 0; vec_idx < num_vectors_needed; ++vec_idx) {
        cout << "Merging SLFOut" << vec_idx + 1 << " into BitOut..." << endl;
        BitOut.insert(BitOut.end(), SLFOut_vectors[vec_idx].begin(), SLFOut_vectors[vec_idx].end());
        
        // 메모리 절약을 위해 사용한 벡터는 즉시 해제
        vector<bool>().swap(SLFOut_vectors[vec_idx]);

    }

    vector<vector<bool>>().swap(pseudo_arrays);
    vector<vector<bool>>().swap(SLFOut_vectors);

    cout << "All " << num_vectors_needed << " vectors processed successfully!" << endl;
    cout << "Final BitOut Size: " << BitOut.size() << " bits" << endl;

    // ★ 안전한 OutputBits 복사 (세그먼트 폴트 방지)
    int outputsize = BitOut.size();
    
    cout << "Output size check:" << endl;
    cout << "  Actual output size: " << outputsize << " bits" << endl;
    cout << "  Copying all data to OutputBits..." << endl;
    
    for (int j = 0; j < outputsize; j++) {
        OutputBits[j] = BitOut[j];
    }

    vector<bool>().swap(BitOut);

    cout << "Transmitter Process Complete!" << endl;
   
    return outputsize;
}