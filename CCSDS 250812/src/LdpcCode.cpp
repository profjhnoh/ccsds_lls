//
// Created by Saurabh on 11/4/16.
//
#include "exponentmat.h"
#include "LdpcCode.h"
#include <cstdlib>      // std::rand, std::srand
#include <iostream>
#include <cmath>
#include <fstream>
#include <algorithm>


using namespace std;

    std::vector<uint8_t> LdpcCode::encode12(std::vector<uint8_t> info_bits) {
    std::vector<uint8_t> codeword(_N, 0);
    std::copy(info_bits.begin(), info_bits.end(), codeword.begin());

    //coderate 1/2 가정
    std::vector<uint8_t> facc(20*_Z, 0);
    for (int i = 0; i < 20*_Z; i++)
    {
        facc[i]= info_bits[i];
    } // facc = infobit의 처음부터 20*_Z 까지

    std::vector<uint8_t> pacc(20*_Z, 0);

    for (int i = 0; i < 20*_Z; ++i) 
   {
      for(int j = 0; j < B_column_mat[i].size(); j++) 
      {
         if (facc[B_column_mat[i][j]]==1)
            pacc[i]++;
      }
    pacc[i] = pacc[i] %2;   
   }
    //cout << "Pacc Size: " << pacc.size() << endl;

    std::vector<uint8_t> pira(40*_Z, 0);
    std::vector<uint8_t> qi(40*_Z, 0);

    for (int col = 0; col < 40 * _Z; ++col) 
    {
        for (auto row : A_column_mat[col]) 
        {
            qi[col] ^= info_bits[row];  // 해당 행의 info_bits 값과 qi[col]을 XOR 연산
        }
    }

    for (int i = 0; i < 40; i++) // 40블록
    {
        for (int j = 0; j < _Z; j++) // 각 블록 내 128개 비트 대해
        {
            if (i == 0)
            {
                pira[j] = qi[j];// 첫 번째 블록에서는 qi값을 복사
            }
            else
            { 
                pira[i*_Z + j] = qi[i*_Z + j] ^ pira[(i-1)*_Z + j]; //누적 XOR 값을 현재 qi의 값과 XOR 연산
            }
        }
    }

    std::vector<uint8_t> piext(80*_Z, 0);
    std::vector<uint8_t> subvec;
    subvec.insert(subvec.end(), info_bits.begin(), info_bits.end());
    subvec.insert(subvec.end(), pacc.begin(), pacc.end());
    subvec.insert(subvec.end(), pira.begin(), pira.end());  
      
    for (int col = 0; col < 80 * _Z; ++col) {
        for (auto row : C_column_mat[col]) {
            piext[col] ^= subvec[row];  // 해당 비트를 XOR 연산
        }
    }    

    std::copy(pacc.begin(), pacc.end(), codeword.begin() + _K);
    std::copy(pira.begin(), pira.end(), codeword.begin() + _K + pacc.size());
    std::copy(piext.begin(), piext.end(),codeword.begin() + _K + pacc.size()+ pira.size());
    return codeword;
}

    std::vector<uint8_t> LdpcCode::encode910(std::vector<uint8_t> info_bits) { 
    std::vector<uint8_t> codeword(_N, 0);
    std::copy(info_bits.begin(), info_bits.end(), codeword.begin());

    // Step 1: facc 계산 (처음 12*_Z 비트)
    std::vector<uint8_t> facc(12*_Z, 0);
    for (int i = 0; i < 12*_Z; i++) {
        facc[i] = info_bits[i];
    }

    // Step 2: pacc 계산 (facc × B^t)
    std::vector<uint8_t> pacc(12*_Z, 0);
    for (int i = 0; i < 12*_Z; ++i) {
        for(int j = 0; j < B_column_mat[i].size(); j++) {
            if (facc[B_column_mat[i][j]] == 1)
                pacc[i]++;
        }
        pacc[i] = pacc[i] % 2;   
    }

    // Step 3: pira 계산
    // qi = info_bits × A^t (크기: 24*_Z)
    std::vector<uint8_t> qi(24*_Z, 0);  // 수정: 216*_Z → 24*_Z
    for (int col = 0; col < 24*_Z; ++col) {
        for (auto row : A_column_mat[col]) {
            qi[col] ^= info_bits[row];
        }
    }

    // pira = qi × (D^t)^{-1}
    // D는 bi-diagonal이므로 back-substitution 사용
    std::vector<uint8_t> pira(24*_Z, 0);
    
    // D 매트릭스는 24*_Z × 24*_Z 크기의 bi-diagonal
    // 여기서는 단순화된 형태로 구현 (실제로는 D 매트릭스 구조에 따라 달라짐)
    for (int i = 0; i < 24; i++) {
        for (int j = 0; j < _Z; j++) {
            if (i == 0) {
                pira[j] = qi[j];  // 첫 번째 블록
            } else {
                pira[i*_Z + j] = qi[i*_Z + j] ^ pira[(i-1)*_Z + j];  // 누적 XOR
            }
        }
    }

    // Step 4: 최종 코드워드 구성 (info_bits, pacc, pira)
    // 9/10에서는 piext(C 매트릭스)를 사용하지 않음
    std::copy(pacc.begin(), pacc.end(), codeword.begin() + _K);
    std::copy(pira.begin(), pira.end(), codeword.begin() + _K + pacc.size());
    
    return codeword;
}

std::vector<uint8_t> LdpcCode::decode(std::vector<float> llr_vec, unsigned max_iter, bool min_sum, LdpcWorkMemory* work_memory) {
    // 결과 벡터
    std::vector<uint8_t> decoded_cw(_N);
    
    // 로컬 작업 메모리 (함수 내부에서만 사용)
    std::unique_ptr<LdpcWorkMemory> local_memory;
    
    // 작업 메모리가 제공되지 않은 경우 로컬 메모리 생성
    if (!work_memory) {
        local_memory = std::make_unique<LdpcWorkMemory>();
        local_memory->initialize(_M, _N, _row_mat);
        work_memory = local_memory.get();
    } else {
        // 제공된 작업 메모리 재사용
        work_memory->reset();
    }
    
    // 초기 LLR 복사
    std::copy(llr_vec.begin(), llr_vec.end(), work_memory->updated_llr.begin());
    
    // 로컬 참조 변수로 작업 (직접 접근을 위해)
    auto& edge_mat = work_memory->edge_mat;
    auto& last_edge_mat = work_memory->last_edge_mat;
    auto& updated_llr = work_memory->updated_llr;
    auto& temp_decoded = work_memory->temp_decoded_cw;
    
    // 디코딩 반복 루프
    for (unsigned iter = 0; iter < max_iter; ++iter) {
        // 체크 노드 업데이트 (수평 단계)
        for (unsigned i_row = 0; i_row < _M; ++i_row) {
            if (i_row >= _row_mat.size()) continue; // 범위 체크
            
            const unsigned row_size = _row_mat[i_row].size();
            for (unsigned i_col_index1 = 0; i_col_index1 < row_size; ++i_col_index1) {
                float tmp;
                if (min_sum) {
                    tmp = 100.0f; // Min-Sum 알고리즘용 초기값
                } else {
                    tmp = 1.0f; // Sum-Product 알고리즘용 초기값
                }
                
                // 체크 노드에 연결된 다른 비트 노드의 메시지를 처리
                for (unsigned i_col_index2 = 0; i_col_index2 < row_size; ++i_col_index2) {
                    if (i_col_index1 == i_col_index2) {
                        continue; // 자기 자신은 제외
                    }
                    
                    unsigned i_col2 = _row_mat[i_row][i_col_index2];
                    if (i_col2 >= updated_llr.size()) continue; // 안전 검사
                    
                    // 내향 메시지 - 이전 외향 메시지 = 순수 메시지
                    float l1 = updated_llr[i_col2] - last_edge_mat[i_row][i_col_index2];
                    
                    
                    if (min_sum) {
                        // Min-Sum 알고리즘
                        float sign_tmp = (tmp < 0.0f) ? -1.0f : 1.0f;
                        float sign_l1 = (l1 < 0.0f) ? -1.0f : 1.0f;
                        tmp = sign_tmp * sign_l1 * std::min(std::abs(l1), std::abs(tmp));
                    } else {
                        // 합곱 알고리즘 (Sum-Product)
                        float tanh_val = tanh(l1 / 2.0f);
                        tmp = tmp * tanh_val;
                    }
                }
                
                if (min_sum) {
                    edge_mat[i_row][i_col_index1] = tmp;
                } else {
                    // tanh 함수의 수치적 안정성을 위한 클리핑
                    if (tmp > 0.999999f) tmp = 0.999999f;
                    if (tmp < -0.999999f) tmp = -0.999999f;
                    edge_mat[i_row][i_col_index1] = 2.0f * atanh(tmp);
                }
            }
        }
        
        // 메시지 업데이트
        last_edge_mat = edge_mat;
        
        // 비트 노드 업데이트 (수직 단계)
        // 초기 LLR 값으로 시작
        std::copy(llr_vec.begin(), llr_vec.end(), updated_llr.begin());
        
        // 각 비트 노드에 대해 체크 노드로부터의 메시지 합산
        for (unsigned i_row = 0; i_row < _M; ++i_row) {
            if (i_row >= _row_mat.size()) continue; // 범위 체크
            
            for (unsigned i_col_index = 0; i_col_index < _row_mat[i_row].size(); ++i_col_index) {
                unsigned i_col = _row_mat[i_row][i_col_index];
                if (i_col < updated_llr.size()) {
                    updated_llr[i_col] += last_edge_mat[i_row][i_col_index];
                }
            }
        }
        
        // 하드 결정 (Hard Decision)
        for (unsigned i_col = 0; i_col < _N; ++i_col) {
            temp_decoded[i_col] = (updated_llr[i_col] <= 0) ? 1 : 0; 
        }
        
        // 패리티 체크로 올바른 코드워드인지 확인
        if (check_codeword(temp_decoded)) {
            // 디코딩 성공
            std::copy(temp_decoded.begin(), temp_decoded.end(), decoded_cw.begin());
            return decoded_cw; // 성공적인 디코딩
        }
    }
    
    // 최대 반복 횟수에 도달 - 마지막 결과 반환
    std::copy(temp_decoded.begin(), temp_decoded.end(), decoded_cw.begin());
    return decoded_cw;
}
#if 0
// LDPC 디코딩 함수 (기존 버전)
    std::vector<uint8_t> LdpcCode::decode(std::vector<float> llr_vec, unsigned max_iter, bool min_sum) {
        // 초기화
        std::vector<std::vector<float>> edge_mat(_M);
        std::vector<std::vector<float>> last_edge_mat(_M);
        std::vector<float> updated_llr = llr_vec;
        std::vector<uint8_t> decoded_cw(_N);
        
        // 메모리 할당 및 초기화
        for (unsigned i_row = 0; i_row < _M; ++i_row) {
            edge_mat[i_row].resize(_row_mat[i_row].size(), 0.0);
            last_edge_mat[i_row].resize(_row_mat[i_row].size(), 0.0);
        }
        
        // 디코딩 반복 루프
        for (unsigned iter = 0; iter < max_iter; ++iter) {
            // 체크 노드 업데이트 (수평 단계)
            for (unsigned i_row = 0; i_row < _M; ++i_row) {
                for (unsigned i_col_index1 = 0; i_col_index1 < _row_mat[i_row].size(); ++i_col_index1) {
                    float tmp = 1.0;
                    if (min_sum)
                        tmp = 100.0;
                    
                    // 체크 노드에 연결된 다른 비트 노드의 메시지를 처리
                    for (unsigned i_col_index2 = 0; i_col_index2 < _row_mat[i_row].size(); ++i_col_index2) {
                        if (i_col_index1 == i_col_index2) {
                            continue; // 자기 자신은 제외
                        }
                        
                        unsigned i_col2 = _row_mat[i_row][i_col_index2];
                        // 내향 메시지 - 이전 외향 메시지 = 순수 메시지
                        float l1 = updated_llr[i_col2] - last_edge_mat[i_row][i_col_index2];
                        
                        // 수치적 안정성을 위한 클리핑
                        l1 = std::min(l1, (float)20.0);
                        l1 = std::max(l1, (float)-20.0);
                        
                        if (min_sum) {
                            // Min-Sum 알고리즘
                            float sign_tmp = (tmp < 0.0) ? -1.0 : 1.0;
                            float sign_l1 = (l1 < 0.0) ? -1.0 : 1.0;
                            tmp = sign_tmp * sign_l1 * std::min(std::abs(l1), std::abs(tmp));
                        } else {
                            // 합곱 알고리즘 (Sum-Product)
                            tmp = tmp * tanh(l1 / 2.0);
                        }
                    }
                    
                    if (min_sum) {
                        edge_mat[i_row][i_col_index1] = tmp;
                    } else {
                        // tanh 함수의 수치적 안정성을 위한 클리핑
                        if (tmp > 0.999999) tmp = 0.999999;
                        if (tmp < -0.999999) tmp = -0.999999;
                        edge_mat[i_row][i_col_index1] = 2.0 * atanh(tmp);
                    }
                }
            }
            
            // 메시지 업데이트
            last_edge_mat = edge_mat;
            
            // 비트 노드 업데이트 (수직 단계)
            // 초기 LLR 값으로 시작
            updated_llr = llr_vec;
            
            // 각 비트 노드에 대해 체크 노드로부터의 메시지 합산
            for (unsigned i_row = 0; i_row < _M; ++i_row) {
                for (unsigned i_col_index = 0; i_col_index < _row_mat[i_row].size(); ++i_col_index) {
                    unsigned i_col = _row_mat[i_row][i_col_index];
                    updated_llr[i_col] += last_edge_mat[i_row][i_col_index];
                }
            }
            
            // 하드 결정 (Hard Decision)
            for (unsigned i_col = 0; i_col < _N; ++i_col) {
                decoded_cw[i_col] = (updated_llr[i_col] <= 0) ? 1 : 0;
            }
            
            // 패리티 체크로 올바른 코드워드인지 확인
            if (check_codeword(decoded_cw)) {
                // std::cout << "LDPC 디코딩 성공 (반복 횟수: " << iter + 1 << ")" << std::endl;
                return decoded_cw; // 성공적인 디코딩
            }
        }
        
        // 최대 반복 횟수에 도달
        // std::cout << "LDPC 디코딩 최대 반복 (" << max_iter << ")까지 수행됨, 오류 가능성 있음" << std::endl;
        return decoded_cw;
    }
#endif

void LdpcCode::generate_Acompact_rep() {
    A_column_mat.resize(216*_Z);    
    A_row_mat.resize(24*_Z);        

    for (unsigned i_col = 0; i_col < 216*_Z; ++i_col)
        A_column_mat.at(i_col).resize(0);

    for (unsigned i_row = 0; i_row < 24*_Z; ++i_row)
        A_row_mat.at(i_row).resize(0);

    for (unsigned i_row = 0; i_row < 24*_Z; ++i_row) {     
        for (unsigned i_col = 0; i_col < 216*_Z; ++i_col) { 
            if (Amatrix.at(i_row).at(i_col) == 1) {        
                A_column_mat.at(i_col).push_back(i_row);   
                A_row_mat.at(i_row).push_back(i_col);      
            }
        }
    }
    cout << "Generate 9/10 Acompact_Mat Complete." << endl;
}

    void LdpcCode::generate_Bcompact_rep() {

    B_column_mat.resize(12*_Z);
    B_row_mat.resize(12*_Z);

    for (unsigned i_col = 0; i_col < 12*_Z; ++i_col)
        B_column_mat.at(i_col).resize(0);

    for (unsigned i_row = 0; i_row < 12*_Z; ++ i_row)
        B_row_mat.at(i_row).resize(0);


    for (unsigned i_col = 0; i_col < 12*_Z; ++i_col) {
        for (unsigned i_row = 0; i_row < 12*_Z; ++ i_row) {
            if (Bmatrix.at(i_col).at(i_row) == 1 ) {
                B_column_mat.at(i_col).push_back(i_row);
                B_row_mat.at(i_row).push_back(i_col);
            }
        }
    }
    cout<< "Generate 9/10 Bcompact_Mat Complete." <<endl;                                          
    }

    void LdpcCode::generate_Acompact1_2_rep() {

        A_column_mat.resize(40*_Z);
        A_row_mat.resize(120*_Z);

        for (unsigned i_col = 0; i_col < 40*_Z; ++i_col)
            A_column_mat.at(i_col).resize(0);

        for (unsigned i_row = 0; i_row < 120*_Z; ++ i_row)
            A_row_mat.at(i_row).resize(0);


        for (unsigned i_col = 0; i_col < 40*_Z ; ++i_col) {
            for (unsigned i_row = 0; i_row < 120*_Z; ++ i_row) {
                if (Amatrix.at(i_col).at(i_row) == 1 ) {
                    A_column_mat.at(i_col).push_back(i_row);
                    A_row_mat.at(i_row).push_back(i_col);
                }
            }
        }
    cout<< "Generate 1/2 Acompact_Mat Complete." <<endl;    
    }

    void LdpcCode::generate_Bcompact1_2_rep() {

    B_column_mat.resize(20*_Z);
    B_row_mat.resize(20*_Z);

    for (unsigned i_col = 0; i_col < 20*_Z; ++i_col)
        B_column_mat.at(i_col).resize(0);

    for (unsigned i_row = 0; i_row < 20*_Z; ++ i_row)
        B_row_mat.at(i_row).resize(0);


    for (unsigned i_col = 0; i_col < 20*_Z; ++i_col) {
        for (unsigned i_row = 0; i_row < 20*_Z; ++ i_row) {
            if (Bmatrix.at(i_col).at(i_row) == 1 ) {
                B_column_mat.at(i_col).push_back(i_row);
                B_row_mat.at(i_row).push_back(i_col);
            }
        }
    }
    cout<< "Generate 1/2 Bcompact_Mat Complete." <<endl;                                          
    } 

    void LdpcCode::generate_Ccompact1_2_rep() {

    C_column_mat.resize(80*_Z);
    C_row_mat.resize(180*_Z);

    for (unsigned i_col = 0; i_col < 80*_Z; ++i_col)
        C_column_mat.at(i_col).resize(0);

    for (unsigned i_row = 0; i_row < 180*_Z; ++ i_row)
        C_row_mat.at(i_row).resize(0);


    for (unsigned i_col = 0; i_col < 80*_Z; ++i_col) {
        for (unsigned i_row = 0; i_row < 180*_Z; ++ i_row) {
            if (Cmatrix.at(i_col).at(i_row) == 1 ) {
                C_column_mat.at(i_col).push_back(i_row);
                C_row_mat.at(i_row).push_back(i_col);
            }
        }
    }
    cout<< "Generate 1/2 Ccompact_Mat Complete." <<endl;                                          
    } 

    bool LdpcCode::check_codeword(std::vector<uint8_t> decoded_cw) {

    bool check = true;
    for ( unsigned i_check = 0; i_check < _M; ++i_check ) {
        uint8_t  c = 0;
        for (unsigned i_col_index = 0; i_col_index < _row_mat.at(i_check).size(); ++i_col_index ){
            unsigned i_col = _row_mat.at(i_check).at(i_col_index);
            c  = c + decoded_cw.at(i_col);
        }
        if ( (c % 2) == 1 ) {
            check = false;
            break;
        }
    }

    return check;

}

void LdpcCode::generate_compact_rep(const std::vector<std::vector<int8_t>>& baseH) {
    // _column_mat, _row_mat 크기 초기화
    _column_mat.resize(_N);
    _row_mat.resize(_M);

    // _column_mat, _row_mat의 각 벡터를 비워줍니다.
    for (unsigned i = 0; i < _column_mat.size(); ++i) _column_mat[i].clear();
    for (unsigned i = 0; i < _row_mat.size(); ++i) _row_mat[i].clear();

    unsigned m_base = baseH.size();   // baseH의 행 수
    unsigned n_base = baseH[0].size(); // baseH의 열 수

    // baseH 행렬을 바탕으로 _row_mat과 _column_mat을 채웁니다.
    for (unsigned i_base = 0; i_base < m_base; ++i_base) {
        for (unsigned j_base = 0; j_base < n_base; ++j_base) {
            int shift = baseH[i_base][j_base];
            if (shift >= 0) { // 유효한 shift 값에 대해서만 처리
                for (unsigned k = 0; k < _Z; ++k) {
                    for (unsigned l = 0; l < _Z; ++l) {
                        // pcmatrix_ldpc 함수와 동일한 조건 사용
                        if ((l - k + _Z) % _Z == shift) {
                            unsigned row = i_base * _Z + k;
                            unsigned col = j_base * _Z + l;
                            
                            // _row_mat과 _column_mat에 값을 추가
                            _row_mat[row].push_back(col);
                            _column_mat[col].push_back(row);
                        }
                    }
                }
            }
        }
    }
/*
    // _row_mat 저장
    std::ofstream row_out("row_mat.txt");
    if (row_out.is_open()) {
        for (unsigned i_row = 0; i_row < _M; ++i_row) {
            for (unsigned i = 0; i < _row_mat[i_row].size(); ++i) {
                row_out << _row_mat[i_row][i];
                if (i < _row_mat[i_row].size() - 1) {
                    row_out << " ";
                }
            }
            row_out << "\n";
        }
        row_out.close();
        std::cout << "Row matrix saved to row_mat.txt" << std::endl;
    } else {
        std::cerr << "Unable to open row file for writing" << std::endl;
    }

    // _column_mat 저장
    std::ofstream col_out("column_mat.txt");
    if (col_out.is_open()) {
        for (unsigned i_col = 0; i_col < _N; ++i_col) {
            for (unsigned i = 0; i < _column_mat[i_col].size(); ++i) {
                col_out << _column_mat[i_col][i];
                if (i < _column_mat[i_col].size() - 1) {
                    col_out << " ";
                }
            }
            col_out << "\n";
        }
        col_out.close();
        
        std::cout << "Column matrix saved to column_mat.txt" << std::endl;
    } else {
        std::cerr << "Unable to open column file for writing" << std::endl;
    }
        */
}

    void LdpcCode::pcmatrix_ldpc(std::vector<std::vector<int8_t>> baseH) {
    // 기존 코드 그대로 사용 (Hmatrix 생성 부분)
    for (int i = 0; i < baseH.size(); ++i) {
        for (int j = 0; j < baseH[0].size(); ++j) {
            if (baseH[i][j] == -1) { // baseH 값이 -1인 경우에는 해당 위치에 0 행렬을 생성
                for (int k = 0; k < _Z; ++k) {
                    for (int l = 0; l < _Z; ++l) {
                        // 해당 위치에는 0 행렬을 생성함
                        Hmatrix[i * _Z + k][(j * _Z + l) % _N] = 0;
                    }
                }
            } else if (baseH[i][j] == 0) { // baseH 값이 0인 경우에는 해당 위치에 단위 행렬을 생성
                for (int k = 0; k < _Z; ++k) {
                    for (int l = 0; l < _Z; ++l) {
                        // 해당 위치에는 단위 행렬을 생성함
                        Hmatrix[i * _Z + k][(j * _Z + l) % _N] = (k == l) ? 1 : 0;
                    }
                }
            } else { // baseH 값이 양수인 경우에는 해당 값만큼 shift된 순환 순열 행렬을 생성
                int shift = baseH[i][j]; // 순열에 따른 이동값
                for (int k = 0; k < _Z; ++k) {
                    for (int l = 0; l < _Z; ++l) {
                        // 순환 순열 행렬을 생성
                        Hmatrix[i * _Z + k][(j * _Z + l) % _N] = ((l - k + _Z) % _Z == shift) ? 1 : 0;
                    }
                }
            }
        }
    }

    if (baseH.size() == 36) { // CodeRate 9/10
        Bmatrix.resize(12*_Z, std::vector<uint8_t>(12*_Z));
        for (int i = 24*_Z; i < 36*_Z; ++i) {
            for (int j = 0; j < 12*_Z; ++j) {
                Bmatrix[i - 24*_Z][j] = Hmatrix[i][j];
            }
        }
        generate_Bcompact_rep();

        Amatrix.resize(24*_Z, std::vector<uint8_t>(216*_Z));
        for (int i = 0; i < 24*_Z; ++i) {
            for (int j = 0; j < 216*_Z; ++j) {
                Amatrix[i][j] = Hmatrix[i][j];
            }
        }
        generate_Acompact_rep();
    }
    else { // Coderate 1/2
        Bmatrix.resize(20*_Z, std::vector<uint8_t>(20*_Z));
        for (int i = 40*_Z; i < 60*_Z; ++i) {
            for (int j = 0; j < 20*_Z; ++j) {
                Bmatrix[i - 40*_Z][j] = Hmatrix[i][j];
            }
        }
        generate_Bcompact1_2_rep();

        Amatrix.resize(40*_Z, std::vector<uint8_t>(120*_Z));
        for (int i = 0; i < 40*_Z; ++i) {
            for (int j = 0; j < 120*_Z; ++j) {
                Amatrix[i][j] = Hmatrix[i][j];
            }
        }
        generate_Acompact1_2_rep();

        Cmatrix.resize(80*_Z, std::vector<uint8_t>(180*_Z));
        for (int i = 60*_Z; i < 140*_Z; ++i) {
            for (int j = 0; j < 180*_Z; ++j) {
                Cmatrix[i - 60*_Z][j] = Hmatrix[i][j];
            }
        }
        generate_Ccompact1_2_rep();
    }

    generate_compact_rep(baseH);
}

void LdpcCode::load_CCSDS_ldpc(unsigned block_length, double rate_index) {
    _Z = 128; // blockSize
    _M = _N - _K;
    
    try {
        // 코드 레이트에 따라 분기
        if (rate_index == 0.9f)
        {
            std::cout << "Loading code rate 9/10 LDPC code..." << std::endl;
            
            // 기본 행렬 크기 설정
            const unsigned int baseH_rows = 36;
            const unsigned int baseH_cols = 252;
            
            // baseH 초기화 (모두 -1로)
            std::vector<std::vector<int8_t>> baseH(baseH_rows, std::vector<int8_t>(baseH_cols, -1));
            
            // exponentmat의 열 수 (실제로는 각 행마다 다를 수 있음)
            // 최대 열 수는 baseH_cols * 2 (각 위치와 값)
            const unsigned int exponentmat_cols = baseH_cols * 2;
            
            // MATLAB 코드와 일치하도록 exponentmat 처리
            // 인덱스 오프셋 수정: MATLAB은 1부터 시작, C++는 0부터 시작
            for (int i = 0; i < baseH_rows; i++) {
                for (int j = 0; j < exponentmat_cols; j += 2) {
                    if (j+1 < exponentmat_cols) {
                        // exponentmat[i][j]는 열 위치, exponentmat[i][j+1]는 시프트 값
                        int col_idx = exponentmat[i][j];
                        
                        // MATLAB에서 1부터 인덱싱하므로 C++에서는 1을 빼야 함
                        // col_idx를 그대로 사용하면 1 오프셋이 발생
                        if (col_idx >= 1 && col_idx <= baseH_cols) { // MATLAB 인덱스 검사
                            // MATLAB: Hb(i,exponentmat(i,j)) = exponentmat(i,j+1)
                            // C++에서는 인덱스를 1 감소시켜야 함
                            baseH[i][col_idx - 1] = exponentmat[i][j+1]; // 1 빼서 0-인덱싱으로 변환
                        }
                        
                        // 데이터의 끝을 감지
                        if (col_idx == 0 || col_idx > baseH_cols) {
                            break;
                        }
                    } else {
                        break;
                    }
                }
            }
            
            // 디버깅: baseH 출력
            std::ofstream debug_file("baseH_debug_910.txt");
            for (int i = 0; i < baseH_rows; i++) {
                for (int j = 0; j < baseH_cols; j++) {
                    debug_file << (int)baseH[i][j] << " ";
                }
                debug_file << std::endl;
            }
            debug_file.close();
            
            // 패리티 체크 행렬 생성
            pcmatrix_ldpc(baseH);
        }
        else // Coderate 1/2
        {
            std::cout << "Loading code rate 1/2 LDPC code..." << std::endl;
            
            // 기본 행렬 크기 설정
            const unsigned int baseH_rows = 140;
            const unsigned int baseH_cols = 260;
            
            // baseH 초기화 (모두 -1로)
            std::vector<std::vector<int8_t>> baseH(baseH_rows, std::vector<int8_t>(baseH_cols, -1));
            
            // exponent1_2mat의 열 수
            const unsigned int exponentmat_cols = baseH_cols * 2;
            
            // MATLAB 코드와 일치하도록 exponent1_2mat 처리
            // 인덱스 오프셋 수정: MATLAB은 1부터 시작, C++는 0부터 시작
            for (int i = 0; i < baseH_rows; i++) {
                for (int j = 0; j < exponentmat_cols; j += 2) {
                    if (j+1 < exponentmat_cols) {
                        int col_idx = exponent1_2mat[i][j];
                        
                        // MATLAB에서 1부터 인덱싱하므로 C++에서는 1을 빼야 함
                        if (col_idx >= 1 && col_idx <= baseH_cols) { // MATLAB 인덱스 검사
                            baseH[i][col_idx - 1] = exponent1_2mat[i][j+1]; // 1 빼서 0-인덱싱으로 변환
                        }
                        
                        // 데이터의 끝을 감지
                        if (col_idx == 0 || col_idx > baseH_cols) {
                            break;
                        }
                    } else {
                        break;
                    }
                }
            }
            /*
            // 디버깅: baseH 출력
            std::ofstream debug_file("baseH_debug_12.txt");
            for (int i = 0; i < baseH_rows; i++) {
                for (int j = 0; j < baseH_cols; j++) {
                    debug_file << (int)baseH[i][j] << " ";
                }
                debug_file << std::endl;
            }
            debug_file.close();
           */ 
            // 패리티 체크 행렬 생성
            pcmatrix_ldpc(baseH);
        }
    }
    catch (const std::exception& e) {
        std::cerr << "Exception in load_CCSDS_ldpc: " << e.what() << std::endl;
    }
    catch (...) {
        std::cerr << "Unknown exception in load_CCSDS_ldpc" << std::endl;
    }
}