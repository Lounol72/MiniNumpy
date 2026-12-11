cmake_minimum_required(VERSION 4.0)
project(MiniNumpy LANGUAGES CXX)


enable_testing()
#==========================================================
# OPTIONS de compilations
#==========================================================

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Type de build : Debug ou Release"
      FORCE)
endif()
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Sanitizers (ASan, UBSan) : actifs par défaut, et seulement en Debug (ils
# ralentissent beaucoup : MonteCarlo passe de 5 s à 3 min). Pour un Debug
# sans eux, par exemple pour déboguer pas à pas une démo lente :
#   cmake -B build -DMNP_SANITIZERS=OFF
# La valeur est gardée dans le cache : repasser -DMNP_SANITIZERS=ON pour les
# remettre.
option(MNP_SANITIZERS "Activer ASan et UBSan dans les builds Debug" ON)
message(STATUS "Type de build : ${CMAKE_BUILD_TYPE}, sanitizers (Debug) : ${MNP_SANITIZERS}")

add_compile_options(-Wall -Wextra -Werror -Wpedantic -Wshadow)
if(MNP_SANITIZERS)
  add_compile_options("$<$<CONFIG:Debug>:-fsanitize=address,undefined>")
  add_link_options("$<$<CONFIG:Debug>:-fsanitize=address,undefined>")
endif()

#==========================================================
# Variables et librairies
#==========================================================

file(GLOB SRCS CONFIGURE_DEPENDS "src/*.cpp")
file(GLOB EXECS CONFIGURE_DEPENDS "apps/*.cpp")
file(GLOB TESTS CONFIGURE_DEPENDS "tests/*.cpp")

add_library(mnp STATIC ${SRCS})
target_include_directories(mnp PUBLIC include)

add_library(doctest INTERFACE)
target_include_directories(doctest INTERFACE third_party)

find_package(TBB REQUIRED)
target_link_libraries(mnp PUBLIC TBB::tbb)

#==========================================================
# Boucles de compilation
#==========================================================

foreach(FICHIER IN LISTS EXECS)
  get_filename_component(EXEC ${FICHIER} NAME_WE)
  add_executable(${EXEC} ${FICHIER})
  target_link_libraries(${EXEC} PRIVATE mnp)
endforeach()

# Tous les tests/*.cpp forment UN SEUL exécutable : main() est dans
# tests/main.cpp (DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN), un fichier par thème.
# Un seul thème : ./main_tests -ts="LU"
add_executable(main_tests ${TESTS})
target_link_libraries(main_tests PRIVATE mnp doctest)
add_test(NAME main_tests COMMAND main_tests)

#==========================================================
# Macros
#==========================================================
macro(create_shell_task TARGET_NAME)
  add_custom_target(${TARGET_NAME}
    COMMAND ${ARGN}
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
COMMENT "Exécution de la tâche : ${TARGET_NAME}"
VERBATIM
  )
endmacro()

#==========================================================
# Hot reload (entr) : recompile et relance à chaque sauvegarde
#   cmake --build <build> --target hot_test
#   cmake --build <build> --target hot_<app>   (ex. hot_main_linalg)
# Ctrl+C pour arrêter, Espace pour forcer, q pour quitter.
# Un nouveau fichier n'est pas surveillé : relancer la cible.
#==========================================================
find_program(ENTR entr)
if(ENTR)
  set(HOT_WATCH
      "find ${CMAKE_SOURCE_DIR}/src ${CMAKE_SOURCE_DIR}/include ${CMAKE_SOURCE_DIR}/apps ${CMAKE_SOURCE_DIR}/tests -type f")

  add_custom_target(hot_test
    COMMAND sh -c "${HOT_WATCH} | ${ENTR} -c sh -c '${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target main_tests && ${CMAKE_BINARY_DIR}/main_tests'"
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    COMMENT "Hot reload : main_tests (Ctrl+C pour arrêter)"
    USES_TERMINAL
    VERBATIM
  )

  foreach(FICHIER IN LISTS EXECS)
    get_filename_component(EXEC ${FICHIER} NAME_WE)
    add_custom_target(hot_${EXEC}
      COMMAND sh -c "${HOT_WATCH} | ${ENTR} -c sh -c '${CMAKE_COMMAND} --build ${CMAKE_BINARY_DIR} --target ${EXEC} && ${CMAKE_BINARY_DIR}/${EXEC}'"
      WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
      COMMENT "Hot reload : ${EXEC} (Ctrl+C pour arrêter)"
      USES_TERMINAL
      VERBATIM
    )
  endforeach()
else()
  message(STATUS "entr introuvable : cibles hot_* désactivées")
endif()
