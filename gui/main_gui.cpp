// SPDX-License-Identifier: GPL-3.0-or-later
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>

#if defined(__APPLE__)
#ifndef GL_SILENCE_DEPRECATION
#define GL_SILENCE_DEPRECATION
#endif
#endif

#define GLFW_INCLUDE_NONE
#include <GLFW/glfw3.h>

#if defined(__APPLE__)
#include <OpenGL/gl3.h>
#elif defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <GL/gl.h>
#else
#include <GL/gl.h>
#endif

#include <imgui.h>
#include <imgui_impl_glfw.h>
#include <imgui_impl_opengl3.h>
#include <imgui_internal.h>
#include <implot.h>

#include "app.hpp"
#include "fonts.hpp"
#include "settings.hpp"

namespace {

void glfwError(int code, const char* description) {
  std::fprintf(stderr, "GLFW error %d: %s\n", code, description);
}

void buildDefaultLayout(ImGuiID dockId) {
  ImGui::DockBuilderRemoveNode(dockId);
  ImGui::DockBuilderAddNode(dockId, ImGuiDockNodeFlags_DockSpace);
  ImGui::DockBuilderSetNodeSize(dockId, ImGui::GetMainViewport()->WorkSize);
  ImGuiID main = dockId;
  const ImGuiID left =
      ImGui::DockBuilderSplitNode(main, ImGuiDir_Left, 0.32f, nullptr, &main);
  const ImGuiID bottom =
      ImGui::DockBuilderSplitNode(main, ImGuiDir_Down, 0.28f, nullptr, &main);
  ImGui::DockBuilderDockWindow("Параметры", left);
  ImGui::DockBuilderDockWindow("Лог", bottom);
  ImGui::DockBuilderDockWindow("Результаты", main);
  ImGui::DockBuilderFinish(dockId);
}

}  // namespace

int main(int argc, char** argv) {
  bool selftest = false;
  for (int i = 1; i < argc; ++i)
    if (std::strcmp(argv[i], "--selftest") == 0) selftest = true;

  glfwSetErrorCallback(glfwError);
  if (!glfwInit()) return 1;

#if defined(__APPLE__)
  glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
  glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 2);
  glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
  glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GLFW_TRUE);
  glfwWindowHint(GLFW_COCOA_RETINA_FRAMEBUFFER, GLFW_TRUE);
  const char* glslVersion = "#version 150";
#else
  glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
  glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
  glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
  const char* glslVersion = "#version 330 core";
#endif

  GLFWwindow* window =
      glfwCreateWindow(1440, 900, "csolve — восстановление распределения",
                       nullptr, nullptr);
  if (window == nullptr) {
    glfwTerminate();
    return 1;
  }
  glfwMakeContextCurrent(window);
  glfwSwapInterval(1);

  IMGUI_CHECKVERSION();
  ImGui::CreateContext();
  ImPlot::CreateContext();
  ImGuiIO& io = ImGui::GetIO();
  io.ConfigFlags |= ImGuiConfigFlags_NavEnableKeyboard;
  io.ConfigFlags |= ImGuiConfigFlags_DockingEnable;
  io.ConfigWindowsMoveFromTitleBarOnly = true;

  std::string iniPath;
  if (!selftest) {
    std::error_code ec;
    std::filesystem::create_directories(gui::configDir(), ec);
    iniPath = gui::imguiIniPath();
    // Migrate a layout saved by older versions in the working directory.
    if (!std::filesystem::exists(iniPath, ec) &&
        std::filesystem::exists("csolve-gui.ini", ec))
      std::filesystem::copy_file("csolve-gui.ini", iniPath, ec);
    io.IniFilename = iniPath.c_str();
  } else {
    // Do not touch the user's layout during CI smoke runs.
    io.IniFilename = nullptr;
  }
  ImGui::StyleColorsDark();
  ImGui::GetStyle().WindowRounding = 5.0f;

  float xscale = 1.0f, yscale = 1.0f;
  glfwGetWindowContentScale(window, &xscale, &yscale);
  const float scale = std::max(1.0f, std::max(xscale, yscale));
  std::string fontPath, fontError;
  gui::loadFonts(scale, &fontPath, &fontError);
  if (selftest)
    std::printf("font: %s\n",
                fontPath.empty() ? "<none: ASCII fallback>" : fontPath.c_str());

  if (!ImGui_ImplGlfw_InitForOpenGL(window, true)) {
    std::fprintf(stderr, "failed to initialize ImGui GLFW backend\n");
    return 1;
  }
  if (!ImGui_ImplOpenGL3_Init(glslVersion)) {
    std::fprintf(stderr, "failed to initialize ImGui OpenGL backend\n");
    return 1;
  }

  gui::App app(!selftest);
  app.setFontWarning(fontError);
  if (selftest) app.startSelfTest();
  int selfTestFrames = 0;

  const bool hasIni =
      !iniPath.empty() && std::filesystem::exists(iniPath);
  bool layoutBuilt = false;

  while (!glfwWindowShouldClose(window) && !app.quitRequested()) {
    glfwPollEvents();

    ImGui_ImplOpenGL3_NewFrame();
    ImGui_ImplGlfw_NewFrame();
    ImGui::NewFrame();

    app.drawMenuBar();

    const ImGuiID dockId = ImGui::GetID("MainDockSpace");
    ImGui::DockSpaceOverViewport(dockId, ImGui::GetMainViewport());
    if (!layoutBuilt) {
      if (!hasIni) buildDefaultLayout(dockId);
      layoutBuilt = true;
    }
    if (app.consumeResetLayout()) buildDefaultLayout(dockId);

    app.draw();

    if (selftest && app.selfTestFinished() && ++selfTestFrames >= 3) break;

    ImGui::Render();
    int fbw = 0, fbh = 0;
    glfwGetFramebufferSize(window, &fbw, &fbh);
    glViewport(0, 0, fbw, fbh);
    glClearColor(0.07f, 0.07f, 0.08f, 1.0f);
    glClear(GL_COLOR_BUFFER_BIT);
    ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
    glfwSwapBuffers(window);
  }

  const bool selftestOk = !selftest || app.selfTestOk();
  if (selftest)
    std::printf("selftest: %s\n", selftestOk ? "ok" : "FAILED");
  app.shutdown();
  if (!selftest && io.IniFilename != nullptr)
    ImGui::SaveIniSettingsToDisk(io.IniFilename);
  ImGui_ImplOpenGL3_Shutdown();
  ImGui_ImplGlfw_Shutdown();
  ImPlot::DestroyContext();
  ImGui::DestroyContext();
  glfwDestroyWindow(window);
  glfwTerminate();
  return selftestOk ? 0 : 1;
}
