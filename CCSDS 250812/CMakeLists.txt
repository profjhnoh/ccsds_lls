cmake_minimum_required(VERSION 3.28.0)
SET ( PROJ_NAME ccsds_lls )
PROJECT ( ${PROJ_NAME} )

find_package( OpenMP )

# set source and headers
SET (SRC_FILES
    src/main.cpp
    src/ccsdsO3KTransmitter.cpp
    src/LdpcCode.cpp
    src/GoldCode.cpp
    src/ccsdsO3KReceiver.cpp
    src/AtmosphericChannel.cpp
    src/PointingError.cpp
)
INCLUDE_DIRECTORIES(h)

ADD_EXECUTABLE( ${PROJ_NAME} ${SRC_FILES} )

# OpenMP 플래그와 라이브러리 링크
if(OpenMP_CXX_FOUND)
    target_compile_options(${PROJ_NAME} PRIVATE ${OpenMP_CXX_FLAGS})
    target_link_libraries(${PROJ_NAME} PRIVATE ${OpenMP_CXX_LIBRARIES})
    # CMake 3.9 이상에서는 아래 방식도 가능
    # target_link_libraries(ccsds_lls PRIVATE OpenMP::OpenMP_CXX)
endif()

