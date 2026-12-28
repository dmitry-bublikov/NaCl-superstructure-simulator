# HNF 7 — parent reference / справочник родителя

[English index](README.md) · [Русский указатель](README_ru.md) · [Algorithms](../ALGORITHMS.md) · [Алгоритмы](../ALGORITHMS_RU.md)

## Geometry and filtering / Геометрия и фильтрация

| Quantity / Величина | Value / Значение |
| --- | --- |
| N per sublattice / на подрешётку | 4 |
| Row HNF / строковая HNF | `1 0 0; 0 1 0; 0 0 4` |
| Total sites / всего позиций | 8 |
| Rank over Q / ранг над Q | 3 |
| Rank over GF(2) / ранг над GF(2) | 3 |
| Rank over GF(3) / ранг над GF(3) | 0 |
| Nullity over Q / размерность ядра над Q | 1 |
| Smith diagonal / диагональ Смита | `3, 3, 3, 0` |
| Canonical anion centre 0, neighbours / соседи анионного центра 0 | `0, 0, 0, 1, 1, 1` |
| Canonical cation centre 0, neighbours / соседи катионного центра 0 | `0, 0, 0, 3, 3, 3` |
| Covered geometric classes / покрываемые геометрические классы | 1, 2, 7 |
| Diagnostic periods / служебные периоды | — |
| `assigned` | 7 |
| Excluded in `assigned` / исключаемые в `assigned` | 1, 2 |
| `exact` | 7 |

The class lists are obtained by executing the current `HNF_filter.cpp` registry. The stencil and exact Smith diagonal are independently calculated from the canonical sites and six offsets of `HNF_geometry.cpp`. Repeated neighbour indices mean multiple bonds; all rows and columns sum to six. Indices start at zero. The specialist's internal ordering can differ from canonical output ordering. `all` accepts the geometric covered set; manual exclusions subtract explicitly selected IDs from that set. Diagnostic IDs are always rejected.

Списки классов получены выполнением реестра актуального `HNF_filter.cpp`. Шаблон и точная диагональ Смита независимо рассчитаны по каноническим позициям и шести смещениям `HNF_geometry.cpp`. Повтор индекса соседа означает кратность связи; суммы всех строк и столбцов равны шести. Индексы начинаются с нуля. Внутренний порядок решателя может отличаться от канонического порядка вывода. `all` допускает геометрически покрываемый набор; ручные исключения вычитают явно выбранные ID из этого набора. Служебные ID всегда исключаются.

## Specialized existence solver (EN)

The four-cycle has local sums three times adjacent-pair sums. The three partitions of four labelled positions into two opposite pairs cover all cycle arrangements up to dihedral equivalence. Evaluate the four cross-pair sums for each partition and match sorted occupied-centre intervals; no recursive chemical search is required. The reduction is for Boolean existence, not for explicit enumeration.

The specialist returns a Boolean for the charge histograms. The common engine then checks the permitted minimum period when necessary. Explicit labelled enumeration uses the universal `Gen-structures` engine, not the specialist's symmetry-reduced histogram search. Strict congruences are used only when their hypotheses hold; see the shared algorithms document. The ranks describe the canonical incidence matrix, not a measured runtime or number of structures.

## Специализированный решатель существования (RU)

В четырёхцикле локальные суммы равны утроенным суммам соседних пар. Три разбиения четырёх позиций на две противоположные пары охватывают все циклические расстановки с точностью до диэдральной эквивалентности. Для каждого разбиения вычисляются четыре перекрёстные суммы и сопоставляются упорядоченные интервалы занятых центров; рекурсивный химический поиск не нужен. Сокращение относится к существованию, а не к явному перечислению.

Решатель возвращает булев ответ для зарядовых гистограмм. Общий модуль при необходимости проверяет разрешённый минимальный период. Явное размеченное перечисление выполняет универсальный `Gen-structures`, а не симметрийно сокращённый поиск гистограмм. Строгие сравнения используются только при выполнении предпосылок; см. общее описание алгоритмов. Ранги характеризуют каноническую матрицу инцидентности, а не измеренное время или число структур.

## Sources and validation / Исходники и проверки

- Production / рабочие модули: [anion / анионный](../../Find-local-balance/HNF/HNF_7_a.cpp), [cation / катионный](../../Find-local-balance/HNF/HNF_7_c.cpp).
- [Original detailed derivation / первоначальный подробный вывод (RU)](../history/Find-local-balance/HNF_7_analysis.md). Historical paths and unrestricted-geometry results are not current CLI instructions / исторические пути и результаты без геометрических исключений не являются актуальными инструкциями CLI.
- [Specialist test report / протокол тестов решателя](../../Find-local-balance/tests/HNF_7_test_results.txt).
- [Current integrated scope / актуальные интеграционные проверки](../validation/TEST_repository_packaging.txt).
