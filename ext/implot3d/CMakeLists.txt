### IMGUI 3D PLOTTING LIBRARY ###
# ImPlot3D v0.5 (https://github.com/brenocq/implot3d, 1db1a2e)
project(implot3d LANGUAGES CXX)

set(SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/implot3d.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/implot3d_demo.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/implot3d_items.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/implot3d_meshes.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/implot3d.h
    ${CMAKE_CURRENT_SOURCE_DIR}/implot3d_internal.h
)

add_library(implot3d ${SOURCES})

target_include_directories(implot3d
	PUBLIC
		$<INSTALL_INTERFACE:/>
		$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
	PRIVATE
		${CMAKE_CURRENT_SOURCE_DIR}
)

target_compile_features(implot3d PRIVATE cxx_std_11)

# The types the plots are instantiated for: every plot function is compiled once per type, and those of viamd only take
# floats and doubles. The default is all ten numeric types, and made this the slowest file of the build. Plotting another
# type is an unresolved symbol: add it to the list.
target_compile_definitions(implot3d PRIVATE "IMPLOT3D_CUSTOM_NUMERIC_TYPES=(float)(double)")

target_link_libraries(implot3d PRIVATE imgui ${VIAMD_STDLIBS})
