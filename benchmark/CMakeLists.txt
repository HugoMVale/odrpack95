add_executable(bench_odr bench_odr.f90)
target_link_libraries(bench_odr PRIVATE odrpack95 ${BLAS_LIBRARIES})
