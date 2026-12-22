### IMGUI PLOTTING LIBRARY ###
project(implot LANGUAGES CXX)

set(SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/implot.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/implot_demo.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/implot_items.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/implot.h
    ${CMAKE_CURRENT_SOURCE_DIR}/implot_internal.h
)

add_library(implot ${SOURCES})

target_include_directories(implot
	PUBLIC
		$<INSTALL_INTERFACE:/>
		$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
	PRIVATE
		${CMAKE_CURRENT_SOURCE_DIR}
)

target_compile_features(implot PRIVATE cxx_std_11)

# The types the plots are instantiated for: every plot function is compiled once per type, and those of viamd only take
# floats and doubles. The default is all ten numeric types, and made this the slowest file of the build. Plotting another
# type is an unresolved symbol: add it to the list.
target_compile_definitions(implot PRIVATE "IMPLOT_CUSTOM_NUMERIC_TYPES=(float)(double)")

target_link_libraries(implot PRIVATE imgui ${VIAMD_STDLIBS})