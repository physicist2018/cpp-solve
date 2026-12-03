# csolve (C++ / Eigen)

Переписывание [`csolve-go`](../Go/csolve-go) на C++23 с Eigen и CMake.
Сохранены численные алгоритмы, форматы входных/выходных данных и структура
отчётов. GUI реализован отдельным приложением `csolve-gui` на Dear ImGui +
ImPlot; TUI не переносился.

## Что реализовано

- **Таблицы сечений** mkbase (`data.txt`, выбор столбцов по именам): `Cext`,
  `Cback`, `S11`, `S22`; внешние каталоги `--tables` и встроенные наборы
  `--type sphere|spheroid|agglomerate|agglomerate-cs`. Встроенные таблицы
  компилируются в бинарник (из `bases/`), поэтому запуск не требует каталога
  с данными; `--tables` и `CSOLVE_BASES` по-прежнему переопределяют источник.
  В бинарник попадает компактный контейнер CSB1: только используемые
  столбцы, значения в `float32` и общие x-сетки (см. «Сборка»).
- **Измерения JSON**: `m`, `backscatter`, `extinction`, `depolarization`.
- **Метод монотонных функций** (`--method monotone`, по умолчанию): NNLS с
  неотрицательными приращениями и регуляризацией гладкости.
- **B-сплайновый метод** (`--method spline`).
- **Порядок ядра** `--kernel-order 1..4` с пересчётом в `dV/dln r`.
- **Выбор γ**: `fixed`, `cv` (LOO-кросс-валидация), `err`.
- **Ансамбль** лучших решений, огибающие, сглаживающий сплайн, кумулятивный
  объём `V(r)`, моменты и логнормальные моды.
- **Линейная деполяризация** `δ_l = (S11−S22)/(S11+S22)·100 %` по столбцам
  таблиц, на всех длинах волн входных данных; ограничение по измеренной `δ_l`
  (`--depol-ratio-cons`, режимы `func`/`rank`, вес `--depol-ratio-w`).
- **Спектры** `α(λ)`, `β(λ)`, `S(λ)=α/β`, `δ_l(λ)` по ансамблю: среднее,
  огибающие, измеренные и «полые» расчётные точки (`--spectra`,
  `--spectrum-points`, `--spectrum-wl-min/max`).
- **Смесь «сферы + несферы»** (`--type sphere+spheroid|sphere+agglomerate`):
  `K_mix = sfrac·K_sphere + (1−sfrac)·K_non`,
  сканирование или фиксация доли сфер (`--sphere-frac`, `--sfrac-min/max`,
  `--n-sfrac`), смешанные δ_l и спектры, вывод доли сфер по концентрации и
  объёму. Нормировка `Cback`: sphere/spheroid — 4π, agglomerate — dσ.
- **Пакетный режим** `--batch`: разбор TXT-профиля, `--batch-thin`, ограничение
  гладкости `S=α/β` по высоте (`--lidar-ratio-cons`), файлы `dist_<H>.txt`,
  `spectrum_<H>.txt`, `moments.txt`, `refractive.txt`, `errors.txt`,
  `delpol.txt`, `lidar_ratios.txt`, `sphere_fraction.txt`, сводные графики.
- **Графики**: два бэкенда.
  - `--plotting gnuplot` (по умолчанию) — форматы `pdf|png|svg`, требуется
    установленный gnuplot;
  - `--plotting internal` — нативный SVG-рендерер без внешних зависимостей
    (header-only Signalsmith plot), только формат `svg`; при запросе `pdf|png`
    формат переключается на `svg` с предупреждением. Оси OX/OY с засечками
    внутрь, сетка пунктиром (major) и точками (minor), утолщённые огибающие и
    приглушённые единичные решения, маркеры на вертикальных профилях. Подписи
    выводятся с `δ_a`, `σ`, `µm`, подстрочными (`_{...}`) и надстрочными
    (`^{...}`) индексами.
  Общие опции: `--out`, `--no-plot`, `--plot-format`, `--plot-dpi`,
  `--plot-font-size`, `--plot-best-limit`. Временные файлы gnuplot пишутся в
  `tmp/` рядом с исполняемым файлом и удаляются после построения
  (`--keep-plot-tmp` сохраняет их); внутреннему бэкенду они не нужны.
- **Отчёты `.docx/.odt`** (`--report`): консольный лог, применённые опции,
  таблицы и графики SVG. При `--report` формат графиков принудительно
  переключается на `svg`; в DOCX SVG встраивается через `asvg:svgBlip`
  (Word 2016+/LibreOffice), в ODT — как `draw:image`. При `--no-plot`
  документ содержит только текст и таблицы.
- Консольный отчёт и JSON-результат с ключами, совпадающими с Go-версией.
- **GUI (`csolve-gui`, опционально)**: Dear ImGui + ImPlot, docking-раскладка,
  формы всех параметров, интерактивные графики (распределение, огибающие,
  коэффициенты, моменты, δ_l, спектры, ансамбль, диагностика `cond`/`||A||`),
  batch-таблица и сводные профили по высотам, автосохранение результатов в
  каталог из раздела «Выход». Встроенные редакторы JSON
  измерений и batch-профиля (таблица и сырой текст), прогресс и отмена
  расчёта, экспорт JSON, SVG-графиков и отчёта `.docx/.odt`.

## Не портировано

- `--tui` (GUI доступен отдельным бинарником `csolve-gui`, а не флагом CLI);
- растровый/PDF-вывод во внутреннем бэкенде: `--plotting internal` умеет
  только SVG; для `pdf|png` используйте `--plotting gnuplot`;
- чтение сжатых таблиц `.gz` (поддерживается только несжатый `data.txt`);
- параллельная сборка матриц (`--jobs` принимается, но расчёт последовательный).

## Сборка

Требования: CMake ≥ 3.20, компилятор с C++23, Eigen 3.3+. gnuplot нужен только
для `--plotting gnuplot` (pdf/png/svg); внутренний SVG-бэкенд зависимостей не
требует. Внутренний рендерер можно отключить при сборке:
`-DCSOLVE_PLOT_INTERNAL=OFF` (тогда `--plotting internal` откатывается на
gnuplot с предупреждением).

Eigen ищется через `find_package(Eigen3)`; иначе CMake скачивает Eigen 3.4.0
(`-DCSOLVE_FETCH_EIGEN=OFF` отключает автоскачивание). Встроенные таблицы
упаковываются в бинарник на этапе сборки; после изменения `bases/**/data.txt`
достаточно пересобрать проект — `embedded_bases.cpp` перегенерируется
автоматически (или соберите с `-DCSOLVE_EMBED_BASES=OFF`).

Генератор `tools/embed_tables.cpp` оставляет только столбцы `x`, `Cext`,
`Cback`, `S11`, `S22`, хранит значения как little-endian `float32`, выносит
одинаковые x-сетки в общую таблицу и укладывает всё в контейнер CSB1
(CRC32). Готовый blob кодируется в base64 и компилируется в бинарник;
внешние библиотеки не требуются. Исходные `data.txt` остаются источником
истины: если понадобятся другие столбцы, базы нужно перегенерировать.

Linux/macOS:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Windows (MinGW-w64):

```bat
cmake -S . -B build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Бинарник: `build/csolve` (`build\csolve.exe`).

### GUI

GUI не входит в CLI-бинарник и по умолчанию выключен, чтобы headless-сборки
и тесты не требовали OpenGL/X11:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCSOLVE_BUILD_GUI=ON
cmake --build build -j
./build/gui/csolve-gui
```

При первой конфигурации CMake скачивает GLFW 3.5.1, Dear ImGui 1.91.9-docking
и ImPlot 0.16 через FetchContent (нужен доступ в сеть). Linux: нужны заголовки
OpenGL и X11 (`libgl1-mesa-dev libx11-dev libxrandr-dev libxinerama-dev
libxcursor-dev libxi-dev`); Wayland в этой сборке отключён. macOS: OpenGL 3.2
(фреймворк OpenGL, deprecated, но работает); Windows: MinGW-w64.

Вместе с бинарником кладётся `fonts/NotoSans-Regular.ttf` (Noto Sans, SIL OFL
1.1; CMake копирует его из `third_party/fonts/`). GUI сначала ищет этот файл,
затем `CSOLVE_GUI_FONT`, затем системные шрифты. Если ни один не найден, GUI
запускается со стандартным ASCII-шрифтом ImGui и предупреждает об этом в
логе.

Раскладка (`imgui.ini`) и параметры расчёта (`settings.ini`, включая редактор
измерений) сохраняются при выходе и восстанавливаются при запуске. Оба файла
лежат рядом с исполняемым файлом `csolve-gui`; каталог можно переопределить
переменной `CSOLVE_GUI_CONFIG=/path/to/dir`. Старая `csolve-gui.ini` из
текущего каталога при первом запуске автоматически копируется рядом с
бинарником. Режим `--selftest` не изменяет настройки и раскладку.

Результаты одиночного расчёта после завершения автоматически сохраняются в
каталог из раздела «Выход»: `result.json` и `result.<ext>` (плюс панели
спектров). Если каталог пуст, используется текущий каталог. Batch пишет свои
файлы (`dist_*.txt`, `moments.txt`, `errors.txt`, …) в тот же каталог; при
пустом поле — в текущий. При внутреннем SVG-бэкенде формат графиков
принудительно переключается на `svg` с предупреждением.

Шрифт содержит латиницу, кириллицу и греческие символы (`α β γ δ λ σ µ`),
поэтому подписи осей и таблиц не зависят от набора шрифтов системы.

GUI и CLI используют один и тот же `csolve_core`: расчёт (`computeRun`),
прогресс/отмена и экспорт вынесены в `src/service.*` и `src/progress.hpp`.
Релизные архивы macOS arm64 и Windows x86_64 содержат оба бинарника
(`csolve` и `csolve-gui`) и каталог `fonts/`; Linux x86_64 пока содержит CLI.

Smoke-проверка GUI (запускает небольшой демо-расчёт через рабочий поток и
завершает процесс с кодом 0/1):

```bash
./build/gui/csolve-gui --selftest
```

## Запуск

Бинарник самодостаточен: встроенные таблицы скомпилированы в него, поэтому
`bases/` нужен только для `CSOLVE_BASES` и `--tables`.

```bash
./build/csolve                                   # демо, agglomerate
./build/csolve --data measurements.json --json out.json
./build/csolve --data measurements.json --type sphere --table-cback 4pi
./build/csolve --type sphere+agglomerate --sphere-frac 0.5
./build/csolve --batch profile.txt --batch-out-dir results --lidar-ratio-cons
./build/csolve --data measurements.json --out result.png --plot-format png
./build/csolve --data measurements.json --report report.docx
./build/csolve --batch profile.txt --batch-out-dir results --report report.odt
```

При `--report` формат графиков всегда `svg` (это требуется для встраивания в
документ); при явном `--out result.png` расширение меняется на `.svg`.

Входной JSON:

```json
{
  "m": { "real": 1.45, "imag": -0.005 },
  "backscatter": { "wavelengths_nm": [355, 532, 1064],
                   "coefficients": [1.44e-4, 1.05e-4, 5.93e-5] },
  "extinction":  { "wavelengths_nm": [355, 532],
                   "coefficients": [5.05e-4, 3.02e-4] },
  "depolarization": { "wavelengths_nm": [532], "coefficients": [18.3] }
}
```

Пакетный TXT (первая строка — заголовок, далее высота и значения):

```
Altitude b355 b532 b1064 a355 a532 dep532
500 7.8e-6 5.5e-6 2.7e-6 4.9e-4 3.0e-4 17.0
700 7.0e-6 5.0e-6 2.4e-6 4.5e-4 2.8e-4 nan
```

Столбцы: `b<nm>` — β, `a<nm>` — α, `dep<nm>` — измеренная δ_l (%). Полный
список опций: `./build/csolve --help`.

Единицы: `β` — `1/(m·sr)`, `α` — `1/m`, радиусы — мкм, `dV/dln r` и `V` — в
`µm³/cm³`.

## Тесты

```bash
ctest --test-dir build --output-on-failure
```

58 тестов: сплайн, квадратура, B-сплайны, NNLS, разбор таблиц, геометрия бинов,
кумулятивный объём, порядки ядра, SVD-обусловленность, сглаживание, CLI,
аналитическая проверка δ_l, сетка спектров, встроенные таблицы, нормировка
смеси, сквозные прогоны monotone/spline/embedded, пакетный режим, смесь,
именование графиков, отчёты `.docx/.odt` (ZIP, XML, SVG), сервисный API
(`computeRun`, прогресс, отмена), round-trip JSON измерений, batch-текста и
настроек GUI, экспорт результата в заданный каталог.

## Структура

```
src/common.*      константы, сетки, интерполяция
src/spline.*      кубический сплайн not-a-knot
src/linalg.*      SVD-МНК, NNLS, ленточный Холецкий
src/basis.*       Гаусс–Лежандр, B-сплайны, геометрия окон/бинов
src/tables.*      разбор data.txt, каталоги mre_*_mim_*, кэш
src/embedded.*    встроенные таблицы, скомпилированные в бинарник
src/kernels.*     K(r), порядок ядра
src/design.*      матрицы A для всех (m, окно)
src/inverse.*     γ, CV/Err, перебор (m, r0, r1)
src/ensemble.*    усреднение по лучшим решениям
src/smoothing.*   сглаживающий сплайн
src/stats.*       моменты и логнормальные моды
src/depol.*       S11/S22, δ_l, ограничение δ_l, ранжирование
src/spectra.*     α(λ), β(λ), S(λ), δ_l(λ), средние распределения
src/mixture.*     смесь sphere+X, смешанные ядра и δ_l
src/prepare.*     таблицы/покрытие/ядра для прогона
src/profile.*     итоговый профиль (δ_l, спектры, моменты)
src/plot.*        выбор бэкенда и gnuplot-бэкенд
src/plot_internal.* нативный SVG-бэкенд (header-only Signalsmith plot)
src/batch.*       пакетный режим, ограничение S(alt), файлы и графики
src/json.*        минимальный JSON-парсер/писатель
src/service.*     расчёт и экспорт без CLI (общие для CLI и GUI)
src/progress.hpp  стадии, прогресс и кооперативная отмена
src/args.*        командная строка и общая валидация параметров
src/report.*      консольный отчёт
src/report_doc.*  отчёты .docx/.odt: ZIP, DOCX/ODT XML, встраивание SVG
src/run.*         конвейер и main
tests/            unit + сквозные тесты
tools/            генератор встроенных таблиц (embed_tables.cpp)
gui/              Dear ImGui приложение: формы, редакторы, ImPlot, batch
third_party/      vendored Signalsmith plot (0BSD), Noto Sans (OFL)
bases/            исходные таблицы (data.txt), встраиваются при сборке
```

## Матрицы на стеке

Рабочие матрицы решателя ограничены по размеру (`nch ≤ 32`, неизвестных
`≤ 64`, строк `≤ 96`) и имеют тип

```cpp
Eigen::Matrix<double, Dynamic, Dynamic, ColMajor, 96, 64>
```

— память внутри объекта (стек), размеры динамические в пределах максимума.
Предвычисленные матрицы `A` для всех окон хранятся одним массивом.

## Лицензия

GPL-3.0-or-later. См. `LICENSE`.


