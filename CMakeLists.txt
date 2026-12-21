cmake_minimum_required(VERSION 3.27)
# Use VCPKG to find and resolve HDF5-static on windows mainly, so we need to check for that before the project() call
include(ext/mdlib/cmake/CheckVCPKG.cmake)

# Must be set before project() so the toolchain picks it up.
if (APPLE AND NOT CMAKE_OSX_DEPLOYMENT_TARGET)
    set(CMAKE_OSX_DEPLOYMENT_TARGET "15.0" CACHE STRING "Minimum macOS deployment version")
endif()

project(viamd LANGUAGES C CXX)

if (APPLE)
    enable_language(OBJC)
endif()

include(ext/mdlib/cmake/Common.cmake)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# If configured using single configuration generator, set default build type to Release
if (NOT EXISTS ${CMAKE_BINARY_DIR}/CMakeCache.txt)
  if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "" FORCE)
  endif()
endif()

# GLOBAL OPTIONS
set_property(GLOBAL PROPERTY USE_FOLDERS OFF)
option(BUILD_SHARED_LIBS OFF)
option(USE_MSVC_RUNTIME_LIBRARY_DLL OFF)

if (USE_MSVC_RUNTIME_LIBRARY_DLL)
    set(CMAKE_MSVC_RUNTIME_LIBRARY MultiThreaded$<$<CONFIG:Debug>:Debug>DLL)
else()
    set(CMAKE_MSVC_RUNTIME_LIBRARY MultiThreaded$<$<CONFIG:Debug>:Debug>)
endif()

# GLFW OPTIONS
option(GLFW_BUILD_EXAMPLES OFF)
option(GLFW_BUILD_TESTS OFF)
option(GLFW_BUILD_DOCS OFF)
option(GLFW_INSTALL OFF)
option(GLFW_VULKAN_STATIC OFF)

if (UNIX AND NOT APPLE)
    option(GLFW_BUILD_WAYLAND OFF)
endif()

# ENKI OPTIONS
option(ENKITS_BUILD_C_INTERFACE OFF)
option(ENKITS_BUILD_EXAMPLES OFF)
option(ENKITS_BUILD_SHARED OFF)
option(ENKITS_INSTALL OFF)

# VIAMD OPTIONS
option(VIAMD_ENABLE_DEFAULT_DATASET "Enable Default Dataset" ON)
option(VIAMD_IMGUI_ENABLE_VIEWPORTS "Enable ImGui Viewports" OFF)
option(VIAMD_CREATE_MACOSX_BUNDLE "Build a macosx bundle instead of just an executable" OFF)
option(VIAMD_LINK_STDLIB_STATIC "Link against stdlib statically" ON)
option(VIAMD_ENABLE_QM "Enable the Quantum Chemistry module" OFF)
option(VIAMD_UNITTEST "Enable viamd unittests" ON)

# Renamed from VIAMD_ENABLE_VELOXCHEM when the module stopped being VeloxChem specific. The old
# name still works so that an existing build directory, script or CI job does not silently produce
# a binary without the module - a rename that turns a feature off without saying so is worse than
# carrying two spellings.
if (VIAMD_ENABLE_VELOXCHEM AND NOT VIAMD_ENABLE_QM)
    message(DEPRECATION "VIAMD_ENABLE_VELOXCHEM is deprecated, use VIAMD_ENABLE_QM instead")
    set(VIAMD_ENABLE_QM ON CACHE BOOL "Enable the Quantum Chemistry module" FORCE)
endif ()
set(VIAMD_MACOS_BUNDLE_ID "org.scanberg.viamd" CACHE STRING "macOS bundle identifier")
set(VIAMD_NUM_WORKER_THREADS "0" CACHE STRING "Number of worker threads (Decrease if you run out of memory during evaluation), 0 = Use available cores")

# MDLIB OPTIONS
set(MD_LINK_STDLIB_STATIC ${VIAMD_LINK_STDLIB_STATIC} CACHE BOOL "" FORCE)

if (VIAMD_ENABLE_QM)
    # What the QM module is mostly fed - VeloxChem and TREXIO - is HDF5, so it brings mdlib's HDF5
    # readers with it (H5MD among them). Without the module they are MD_ENABLE_HDF5 on its own.
    # Molden needs nothing and is always built.
    set(MD_ENABLE_HDF5 ON CACHE BOOL "" FORCE)
endif ()

find_package(OpenGL REQUIRED)

# Before the add_subdirectory() calls, and unconditionally. enable_testing() applies to this
# directory and the ones added below it, and ctest only descends from a CTestTestfile.cmake at
# the build root - which is generated only if testing was enabled in the top-level scope. mdlib
# calls enable_testing() itself, but that is its own scope: without this line, ctest run from a
# viamd build directory reports "Total Tests: 0" and finds neither suite.
enable_testing()

add_subdirectory(ext/mdlib)
add_subdirectory(ext/glfw)
add_subdirectory(ext/imgui)

if (UNIX AND NOT APPLE)
    # nativefiledialog-extended (ext/nativefiledialog) build options for Linux.
    #
    # Wayland support pulls in an extra wayland-protocols dependency (wayland-scanner +
    # generated headers) that VIAMD doesn't otherwise need; ThinLinc / X11-forwarded remote
    # sessions (e.g. PDC's Dardel) are X11, not Wayland, so leave it off.
    set(NFD_WAYLAND OFF CACHE BOOL "" FORCE)

    # GTK3 file dialogs run in-process (gtk_dialog_run), so opening one can never hang VIAMD on
    # a stuck child process the way the old zenity-via-fork() backend could. The xdg-desktop-
    # portal (D-Bus) backend is the alternative, but it depends on a portal service being
    # registered on the session bus, which most remote-desktop/HPC ThinLinc sessions do not run
    # -- so it trades one hang-prone dependency for another. Default to GTK3; flip this on only
    # if GTK3 dev headers aren't available wherever you're building.
    option(VIAMD_NFD_USE_PORTAL "Use the xdg-desktop-portal D-Bus backend instead of GTK3 for native file dialogs on Linux" OFF)
    set(NFD_PORTAL ${VIAMD_NFD_USE_PORTAL} CACHE BOOL "" FORCE)
endif()

add_subdirectory(ext/nativefiledialog)
add_subdirectory(ext/stb)
add_subdirectory(ext/enkiTS)
add_subdirectory(ext/ImGuiColorTextEdit)
add_subdirectory(ext/implot)
add_subdirectory(ext/implot3d)
add_subdirectory(ext/imgui_notify)
add_subdirectory(ext/md4c)
add_subdirectory(ext/imgui_md)

# Copy many of the fields from mdlib
set(VIAMD_EXTRA_LIBS)
set(VIAMD_FLAGS ${MD_FLAGS})
set(VIAMD_FLAGS_DEB ${MD_FLAGS_DEB})
set(VIAMD_FLAGS_REL ${MD_FLAGS_REL})
set(VIAMD_LINK_FLAGS ${MD_LINK_FLAGS})
set(VIAMD_LINK_FLAGS_DEB ${MD_LINK_FLAGS_DEB})
set(VIAMD_LINK_FLAGS_REL ${MD_LINK_FLAGS_REL})
set(VIAMD_DEFINES)

if (VIAMD_LINK_STDLIB_STATIC)
    if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        set(VIAMD_EXTRA_LIBS "-static-libgcc -static-libstdc++")
    endif()
    set(glfw_LIBRARIES ${VIAMD_EXTRA_LIBS})
endif()

if (UNIX AND NOT APPLE)
    list(APPEND VIAMD_EXTRA_LIBS X11)
endif()


if (CMAKE_C_COMPILER_ID STREQUAL "GNU") # GCC
    set(VIAMD_FLAGS ${VIAMD_FLAGS} "-fms-extensions") #Silence pesky warnings of anonymous structs in vector types
endif()

# Core sources are listed, extension points are globbed.
#
# src, src/app and src/gfx are the application itself: the set of files is part of its structure, so
# it is written down where it can be reviewed. src/components and test are where someone adds to
# viamd without needing to know anything about this file, so those are globbed - dropping a folder
# into components, or a test into test, is all it takes.
#
# CONFIGURE_DEPENDS is what makes the globbing safe. The old advice against file(GLOB) was that it
# ran at configure time only, so a file added afterwards silently stayed out of the build until
# someone re-ran cmake by hand; since cmake 3.12 the generated build system re-checks the glob on
# every build and re-configures when the set changes. What remains of the trade is that a globbed
# folder *defines* what is built - a stray file joins the build silently, and a file that was never
# git added builds locally but not for anybody else. So nothing that is not meant to be built
# belongs in one; src/deprecated is where that goes and it is not globbed.

# The part of the application which links without one: no ImGui, no OpenGL and no ApplicationState (test/README.md says
# what that means). It is what the tests cover, and is compiled once for viamd and viamd_test, as viamd_core. The
# *_core.cpp of the components belong to it too and are found, not listed.
set(CORE_FILES
    src/serialization_utils.cpp
    src/event.cpp
    src/task_system.cpp
    src/timeline_periods.cpp
    src/representation_tree.cpp
    src/loader.cpp
    src/file_list.cpp
    src/load_order.cpp
    src/gfx/camera_utils.cpp
    src/cartoon_glyphs.cpp
    src/color_utils.cpp
    src/script_engine.cpp
    src/script_engine_v1.cpp
    src/script_engine_v2.cpp
    src/script_suggestions.cpp
    src/script_suggestions_vial.cpp
    src/system_labels.cpp
    src/plot_periodic_core.cpp
    src/display_units.cpp
    src/plane.cpp
    src/transfer_function.cpp
    src/window_menu.cpp
    src/density_cache.cpp
)

set(SRC_FILES
    src/app_settings.cpp
    src/color_scale.cpp
    src/density_map.cpp
    src/layer_groups.cpp
    src/display_units_settings.cpp
    src/surface_field.cpp
    src/gostshyp.cpp
    src/field.cpp
    src/attribute_access.cpp
    src/glyphs.cpp
    src/vdw_surface.cpp
    src/qm_placement.cpp
    src/load_order.h
    src/filter_input.cpp
    src/image.cpp
    src/imgui_widgets.cpp
    src/implot_widgets.cpp
    src/main.cpp
    src/plot_series.cpp
    src/plot_periodic.cpp
    src/property_grid.cpp
    src/representation.cpp
    src/script_editor.cpp
    src/script_engine.h
    src/script_engine_impl.h
    src/script_reference.cpp
    src/system_labels.h
    src/timeline_periods_ui.cpp
    src/viamd.cpp
    src/iso_meshes.cpp
    src/es_planes.cpp
    src/transfer_function_widget.cpp
    src/window_menu_draw.cpp

    src/app_settings.h
    src/cartoon_glyphs.h
    src/color_scale.h
    src/color_utils.h
    src/display_units.h
    src/surface_field.h
    src/density_cache.h
    src/iso_meshes.h
    src/event.h
    src/file_list.h
    src/filter_input.h
    src/image.h
    src/imgui_widgets.h
    src/implot_widgets.h
    src/loader.h
    src/plot_series.h
    src/plot_periodic.h
    src/plot_periodic_core.h
    src/property_grid.h
    src/representation.h
    src/representation_tree.h
    src/script_editor.h
    src/script_reference.h
    src/script_suggestions.h
    src/serialization_utils.h
    src/task_system.h
    src/timeline_periods.h
    src/timeline_periods_ui.h
    src/viamd.h
    src/viamd_event.h
    src/window_menu.h
)

set(APP_FILES
    src/app/application.cpp
    src/app/imgui_impl_glfw.cpp
    src/app/imgui_impl_opengl3.cpp

    src/app/application.h
    src/app/IconsFontAwesome6.h
    src/app/imgui_impl_glfw.h
    src/app/imgui_impl_opengl3.h
    src/app/imgui_impl_opengl3_loader.h
)

set(GFX_FILES
    src/gfx/gbuffer.cpp
    src/gfx/gl_utils.cpp
    src/gfx/immediate_draw_utils.cpp
    src/gfx/postprocessing_utils.cpp
    src/gfx/volumerender_utils.cpp
    src/gfx/isomesh_utils.cpp
    src/gfx/profiler.cpp

    src/gfx/camera.h
    src/gfx/camera_utils.h
    src/gfx/gbuffer.h
    src/gfx/gl.h
    src/gfx/gl_utils.h
    src/gfx/immediate_draw_utils.h
    src/gfx/postprocessing_utils.h
    src/gfx/view_param.h
    src/gfx/volumerender_utils.h
    src/gfx/isomesh_utils.h
    src/gfx/profiler.h
)

# One folder per component under src/components. Adding a component means adding its folder; there
# is nothing to edit here.
file(GLOB COMP_FILES CONFIGURE_DEPENDS
    src/components/*/*.cpp
    src/components/*/*.h
    src/components/*/*.inl
)

# The one component behind a build option. Everything else in the folder is unconditional.
if (NOT VIAMD_ENABLE_QM)
    list(FILTER COMP_FILES EXCLUDE REGEX "/components/qm/")
endif()

# foo_core.cpp of a component is its computation, linkable without an application: it goes with CORE_FILES
set(COMP_CORE_FILES ${COMP_FILES})
list(FILTER COMP_CORE_FILES INCLUDE REGEX "_core\\.cpp$")
list(FILTER COMP_FILES EXCLUDE REGEX "_core\\.cpp$")

set(SHADER_FILES 
    src/shaders/compose_deferred.frag
    src/shaders/temporal.frag
    src/shaders/luma.frag
    src/shaders/fxaa.frag
    src/shaders/tonemap/display.frag
    src/shaders/tonemap/fast_reversible.frag
    src/shaders/dof/dof_prepass.frag
    src/shaders/dof/dof_tile.frag
    src/shaders/dof/dof_gather.frag
    src/shaders/dof/dof_near_down.frag
    src/shaders/dof/dof_near.frag
    src/shaders/dof/dof_fill.frag
    src/shaders/dof/dof_composite.frag
    src/shaders/velocity/blit_velocity.frag
    src/shaders/velocity/blit_velocity_dilate.frag
    src/shaders/velocity/blit_tilemax.frag
    src/shaders/velocity/blit_neighbormax.frag
    src/shaders/volume/dvr.frag
    src/shaders/volume/isosurface.frag
    src/shaders/volume/isosurface_fast.frag
    src/shaders/volume/block_minmax.frag
    src/shaders/volume/cell_minmax.frag
    src/shaders/volume/block_proxy.vert
    src/shaders/volume/block_proxy.frag
    src/shaders/volume/splat_color.comp
    src/shaders/volume/isomesh.vert
    src/shaders/volume/isomesh.frag
    src/shaders/volume/isomesh_accumulate.frag
    src/shaders/ssao/depth_downsample.frag
    src/shaders/ssao/ssao.frag
    src/shaders/ssao/ssao_temporal.frag
    src/shaders/ssao/ssao_bitmask.frag
    src/shaders/ssao/blur.frag
    src/shaders/ssao/upsample.frag
    src/shaders/shadows/screen_space.frag
    src/shaders/glyphs/point_glyph.vert
    src/shaders/glyphs/point_glyph.frag
    src/shaders/vdw/vdw_surface.vert
    src/shaders/vdw/vdw_surface.frag
    src/shaders/vdw/vdw_shade.frag
)

# Bake shaders into a single header file
create_resources("${SHADER_FILES}" "gen/shaders.inl")

# The script reference is plain Markdown that lives with the implementation in mdlib. It is baked into the executable
# and shown in the Script Reference window. Re-run the configure step when it changes (handled by CMAKE_CONFIGURE_DEPENDS).
set(SCRIPT_REFERENCE_MD "${CMAKE_CURRENT_SOURCE_DIR}/ext/mdlib/docs/script_reference.md")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${SCRIPT_REFERENCE_MD}")
create_resources("${SCRIPT_REFERENCE_MD}" "gen/script_reference.inl")
set(VIAL_REFERENCE_MD "${CMAKE_CURRENT_SOURCE_DIR}/ext/mdlib/docs/vial_reference.md")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${VIAL_REFERENCE_MD}")
create_resources("${VIAL_REFERENCE_MD}" "gen/vial_reference.inl")

source_group("src" FILES ${SRC_FILES} ${CORE_FILES})
source_group("src/app" FILES ${APP_FILES})
source_group("src/gfx" FILES ${GFX_FILES})
source_group("shaders" FILES ${SHADER_FILES})
source_group("src/component" FILES ${COMP_FILES} ${COMP_CORE_FILES})

if (APPLE AND VIAMD_CREATE_MACOSX_BUNDLE)
    set(MACOSX_ICON ${CMAKE_CURRENT_SOURCE_DIR}/icon/viamd.icns)
    set_source_files_properties(${MACOSX_ICON} PROPERTIES MACOSX_PACKAGE_LOCATION "Resources")
endif()

add_library(viamd_core OBJECT ${CORE_FILES} ${COMP_CORE_FILES})
target_compile_definitions(viamd_core PRIVATE ${MD_DEFINES})
target_compile_options(viamd_core PRIVATE ${VIAMD_FLAGS} $<$<CONFIG:Debug>:${VIAMD_FLAGS_DEB}> $<$<CONFIG:Release>:${VIAMD_FLAGS_REL}>)
target_compile_features(viamd_core PRIVATE cxx_std_20)
# Neither ImGui nor gl3w is on the path, so a unit that comes to need them does not compile here
target_include_directories(viamd_core PRIVATE src)
target_link_libraries(viamd_core PUBLIC mdlib enkiTS)

add_executable(viamd ${MACOSX_ICON} ${SRC_FILES} ${APP_FILES} ${GFX_FILES} ${SHADER_FILES} ${COMP_FILES})

if (APPLE AND VIAMD_CREATE_MACOSX_BUNDLE)
    set_target_properties(viamd PROPERTIES
        MACOSX_BUNDLE TRUE
        MACOSX_BUNDLE_BUNDLE_NAME "viamd"
        MACOSX_BUNDLE_ICON_FILE viamd.icns
        MACOSX_BUNDLE_GUI_IDENTIFIER "${VIAMD_MACOS_BUNDLE_ID}"
    )
endif()

# What viamd finds relative to itself -- the basis sets and the default dataset -- is installed
# beside it, in the same layout as the build tree's bin directory (see the copies below). The
# install tree is the one to ship: unlike the build tree it holds no tests, benchmarks or debug
# files. On Linux this puts data under bin/, which suits a self-contained install prefix but not
# a system-wide one; that would need a share/ lookup in the code as well.
install(TARGETS viamd DESTINATION bin)

if (UNIX AND NOT APPLE)
    # Linux metadata
    install(FILES viamd.desktop DESTINATION share/applications)
    install(FILES viamd.metainfo.xml DESTINATION share/metainfo)
	install(FILES icon/viamd.png DESTINATION share/icons)
endif()

if (WIN32)
    target_sources(viamd PRIVATE icon.rc)
    if (VIAMD_LINK_STDLIB_STATIC)
        set_property(TARGET viamd viamd_core PROPERTY MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
    else()
        set_property(TARGET viamd viamd_core PROPERTY MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL")
    endif()
endif()

set(VIAMD_BIN_DIR "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}")
get_property(_is_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if (_is_multi_config)
    # Multi-config generators (Xcode, Visual Studio) append the config name at build time
    set(VIAMD_BIN_DIR "${CMAKE_RUNTIME_OUTPUT_DIRECTORY}/$<CONFIG>")
endif()

if (VIAMD_ENABLE_QM)
    if (APPLE AND VIAMD_CREATE_MACOSX_BUNDLE)
        # Bundle build: embed basis files inside Contents/MacOS/basis/ so that
        # the exe-relative lookup in md_vlx.c finds them without any code changes.
        file(GLOB_RECURSE _BASIS_FILES "${CMAKE_CURRENT_SOURCE_DIR}/ext/mdlib/ext/veloxchem/basis/*")
        target_sources(viamd PRIVATE ${_BASIS_FILES})
        set_source_files_properties(${_BASIS_FILES} PROPERTIES MACOSX_PACKAGE_LOCATION "MacOS/basis")
    else()
        create_copy_resource_dir_target(viamd_copy_basis "${CMAKE_CURRENT_SOURCE_DIR}/ext/mdlib/ext/veloxchem/basis" "${VIAMD_BIN_DIR}/basis")
        add_dependencies(viamd viamd_copy_basis)
        install(DIRECTORY ext/mdlib/ext/veloxchem/basis/ DESTINATION bin/basis)
    endif()
endif()

if (VIAMD_ENABLE_DEFAULT_DATASET)
    if (APPLE AND VIAMD_CREATE_MACOSX_BUNDLE)
        # Bundle build: embed dataset files inside Contents/MacOS/datasets/ so that
        # the exe-relative lookup in main.cpp finds them without any code changes.
        file(GLOB_RECURSE _DS_FILES "${CMAKE_CURRENT_SOURCE_DIR}/datasets/*")
        target_sources(viamd PRIVATE ${_DS_FILES})
        set_source_files_properties(${_DS_FILES} PROPERTIES MACOSX_PACKAGE_LOCATION "MacOS/datasets")
    else()
        create_copy_resource_dir_target(viamd_copy_datasets "${CMAKE_CURRENT_SOURCE_DIR}/datasets" "${VIAMD_BIN_DIR}/datasets")
        add_dependencies(viamd viamd_copy_datasets)
        install(DIRECTORY datasets/ DESTINATION bin/datasets)
    endif()
    # The resource names itself completely: the folder and the file were split between this
    # file and main.cpp, so the identity of the default dataset lived in two places.
    set(VIAMD_DEFINES ${VIAMD_DEFINES} VIAMD_DEFAULT_DATASET=\"datasets/1ALA-500.pdb\")
endif()

target_compile_definitions(viamd PRIVATE
    ${VIAMD_DEFINES}
    VIAMD_NUM_WORKER_THREADS=${VIAMD_NUM_WORKER_THREADS}
    VIAMD_IMGUI_ENABLE_VIEWPORTS=$<BOOL:${VIAMD_IMGUI_ENABLE_VIEWPORTS}>
    ${MD_DEFINES}
)

# We just hijack the warning and compile flags from mdlib
target_compile_options(viamd PRIVATE ${VIAMD_FLAGS} $<$<CONFIG:Debug>:${VIAMD_FLAGS_DEB}> $<$<CONFIG:Release>:${VIAMD_FLAGS_REL}>)

target_compile_features(viamd PRIVATE cxx_std_20)

target_include_directories(viamd
    PRIVATE
        src
        gen
        ext/gl3w
        ext/imgui
        ext/enkiTS/src
)

set_target_properties(viamd PROPERTIES
    VS_DEBUGGER_WORKING_DIRECTORY "${VIAMD_BIN_DIR}")

# Enable Vulkan validation layers when debugging in Visual Studio.
# Only applies when the Vulkan backend is active (MD_ENABLE_GPU=ON, non-Apple).
if (MD_ENABLE_GPU AND NOT APPLE AND WIN32)
    set_target_properties(viamd PROPERTIES
        VS_DEBUGGER_ENVIRONMENT "VK_INSTANCE_LAYERS=VK_LAYER_KHRONOS_validation\nVK_LOADER_DEBUG=error")
endif()

target_link_options(viamd PRIVATE ${VIAMD_LINK_FLAGS} $<$<CONFIG:Debug>:${VIAMD_LINK_FLAGS_DEB}> $<$<CONFIG:Release>:${VIAMD_LINK_FLAGS_REL}>)
target_link_libraries(viamd
    viamd_core
    glfw
    nfd
    mdlib
    stb
    enkiTS
    ImGuiColorTextEdit
    implot
    implot3d
    imgui_notify
    imgui_md
    ${VIAMD_EXTRA_LIBS}
)

if (VIAMD_UNITTEST)
    add_subdirectory(test)
endif()

# Every executable in the bin directory that reads VeloxChem files looks for the basis sets beside
# itself (md_vlx.c), not only viamd. mdlib leaves the copy to us when embedded, so its tests and
# benchmarks wait for this one too.
if (TARGET viamd_copy_basis)
    foreach(_exe viamd_test md_unittest md_benchmark)
        if (TARGET ${_exe})
            add_dependencies(${_exe} viamd_copy_basis)
        endif()
    endforeach()
endif()

