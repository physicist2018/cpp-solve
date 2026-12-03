# Dear ImGui desktop application. Kept optional so the CLI stays dependency
# free and headless builds/tests do not need X11/OpenGL.

include(FetchContent)

find_package(OpenGL REQUIRED)
find_package(Threads REQUIRED)

# --- GLFW ---------------------------------------------------------------
set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(GLFW_INSTALL OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_WAYLAND OFF CACHE BOOL "" FORCE)
set(GLFW_BUILD_X11 ON CACHE BOOL "" FORCE)
FetchContent_Declare(
  glfw
  GIT_REPOSITORY https://github.com/glfw/glfw.git
  GIT_TAG 3.5.1
  GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(glfw)

# --- ImGui / ImPlot (sources only, custom targets) -----------------------
FetchContent_Declare(
  imgui
  GIT_REPOSITORY https://github.com/ocornut/imgui.git
  GIT_TAG v1.91.9-docking
  GIT_SHALLOW TRUE)
FetchContent_Declare(
  implot
  GIT_REPOSITORY https://github.com/epezent/implot.git
  GIT_TAG v0.16
  GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(imgui implot)

add_library(csolve_imgui STATIC
  ${imgui_SOURCE_DIR}/imgui.cpp
  ${imgui_SOURCE_DIR}/imgui_draw.cpp
  ${imgui_SOURCE_DIR}/imgui_tables.cpp
  ${imgui_SOURCE_DIR}/imgui_widgets.cpp
  ${imgui_SOURCE_DIR}/misc/cpp/imgui_stdlib.cpp
  ${imgui_SOURCE_DIR}/backends/imgui_impl_glfw.cpp
  ${imgui_SOURCE_DIR}/backends/imgui_impl_opengl3.cpp
)
target_include_directories(csolve_imgui SYSTEM PUBLIC
  ${imgui_SOURCE_DIR}
  ${imgui_SOURCE_DIR}/backends
  ${imgui_SOURCE_DIR}/misc/cpp)
target_compile_definitions(csolve_imgui PUBLIC IMGUI_DEFINE_MATH_OPERATORS)
target_link_libraries(csolve_imgui PUBLIC glfw OpenGL::GL Threads::Threads)

add_library(csolve_implot STATIC
  ${implot_SOURCE_DIR}/implot.cpp
  ${implot_SOURCE_DIR}/implot_items.cpp
)
target_include_directories(csolve_implot SYSTEM PUBLIC ${implot_SOURCE_DIR})
target_link_libraries(csolve_implot PUBLIC csolve_imgui)

if(APPLE)
  target_compile_definitions(csolve_imgui PUBLIC GL_SILENCE_DEPRECATION)
endif()

# --- application ---------------------------------------------------------
add_library(csolve_gui_lib STATIC
  app.cpp
  job.cpp
  plot_views.cpp
  file_dialog.cpp
  fonts.cpp
  settings.cpp
)
target_include_directories(csolve_gui_lib PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(csolve_gui_lib PUBLIC csolve_core csolve_imgui csolve_implot)

if(MSVC)
  target_compile_options(csolve_gui_lib PRIVATE /W4 /permissive- /utf-8)
else()
  target_compile_options(csolve_gui_lib PRIVATE -Wall -Wextra -Wpedantic)
endif()

if(WIN32)
  add_executable(csolve-gui WIN32 main_gui.cpp)
else()
  add_executable(csolve-gui main_gui.cpp)
endif()
target_link_libraries(csolve-gui PRIVATE csolve_gui_lib)

# Keep a font with Cyrillic/Greek glyphs next to the binary. It is used before
# any system font, so rendering does not depend on the host's font set.
set(CSOLVE_GUI_FONT_FILE
    "${CMAKE_CURRENT_SOURCE_DIR}/../third_party/fonts/NotoSans-Regular.ttf")
set(CSOLVE_GUI_FONT_LICENSE
    "${CMAKE_CURRENT_SOURCE_DIR}/../third_party/fonts/LICENSE-NotoSans.txt")
if(EXISTS "${CSOLVE_GUI_FONT_FILE}")
  add_custom_command(TARGET csolve-gui POST_BUILD
    COMMAND ${CMAKE_COMMAND} -E make_directory
            "$<TARGET_FILE_DIR:csolve-gui>/fonts"
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "${CSOLVE_GUI_FONT_FILE}"
            "$<TARGET_FILE_DIR:csolve-gui>/fonts/NotoSans-Regular.ttf"
    COMMENT "Copying bundled GUI font")
  if(EXISTS "${CSOLVE_GUI_FONT_LICENSE}")
    add_custom_command(TARGET csolve-gui POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
              "${CSOLVE_GUI_FONT_LICENSE}"
              "$<TARGET_FILE_DIR:csolve-gui>/fonts/LICENSE-NotoSans.txt"
      COMMENT "Copying bundled GUI font license")
  endif()
endif()
