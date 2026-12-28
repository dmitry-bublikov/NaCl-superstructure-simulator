# HNF 52 — parent reference / справочник родителя

[English index](README.md) · [Русский указатель](README_ru.md) · [Algorithms](../ALGORITHMS.md) · [Алгоритмы](../ALGORITHMS_RU.md)

## Geometry and filtering / Геометрия и фильтрация

| Quantity / Величина | Value / Значение |
| --- | --- |
| N per sublattice / на подрешётку | 20 |
| Row HNF / строковая HNF | `1 0 3; 0 1 12; 0 0 20` |
| Total sites / всего позиций | 40 |
| Rank over Q / ранг над Q | 20 |
| Rank over GF(2) / ранг над GF(2) | 18 |
| Rank over GF(3) / ранг над GF(3) | 15 |
| Nullity over Q / размерность ядра над Q | 0 |
| Smith diagonal / диагональ Смита | `1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 3, 3, 3, 24, 24` |
| Canonical anion centre 0, neighbours / соседи анионного центра 0 | `0, 1, 4, 8, 11, 12` |
| Canonical cation centre 0, neighbours / соседи катионного центра 0 | `0, 8, 9, 12, 16, 19` |
| Covered geometric classes / покрываемые геометрические классы | 1, 3, 13, 15, 41, 52 |
| Diagnostic periods / служебные периоды | — |
| `assigned` | 15, 41, 52 |
| Excluded in `assigned` / исключаемые в `assigned` | 1, 3, 13 |
| `exact` | 52 |

The class lists are obtained by executing the current `HNF_filter.cpp` registry. The stencil and exact Smith diagonal are independently calculated from the canonical sites and six offsets of `HNF_geometry.cpp`. Repeated neighbour indices mean multiple bonds; all rows and columns sum to six. Indices start at zero. The specialist's internal ordering can differ from canonical output ordering. `all` accepts the geometric covered set; manual exclusions subtract explicitly selected IDs from that set. Diagnostic IDs are always rejected.

Списки классов получены выполнением реестра актуального `HNF_filter.cpp`. Шаблон и точная диагональ Смита независимо рассчитаны по каноническим позициям и шести смещениям `HNF_geometry.cpp`. Повтор индекса соседа означает кратность связи; суммы всех строк и столбцов равны шести. Индексы начинаются с нуля. Внутренний порядок решателя может отличаться от канонического порядка вывода. `all` допускает геометрически покрываемый набор; ручные исключения вычитают явно выбранные ID из этого набора. Служебные ID всегда исключаются.

## Specialized existence solver (EN)

The 20-site cyclic stencil uses a mod-2 kernel constant on each parity class and a mod-3 kernel with period ten and five independent basis vectors. CRT yields 4×3^5 residue vectors; permitted lifts and exact histograms form the strict table. General fixed-D interval search uses the same weighted geometry. Assigned classes are 15, 41 and 52, of indices 5, 10 and 20 respectively. A configuration actually classified as minimum 52 has no smaller label-preserving translation cell.

The specialist returns a Boolean for the charge histograms. The common engine then checks the permitted minimum period when necessary. Explicit labelled enumeration uses the universal `Gen-structures` engine, not the specialist's symmetry-reduced histogram search. Strict congruences are used only when their hypotheses hold; see the shared algorithms document. The ranks describe the canonical incidence matrix, not a measured runtime or number of structures.

## Специализированный решатель существования (RU)

Циклический шаблон на 20 позициях использует ядро mod 2, постоянное на каждом классе чётности, и ядро mod 3 периода десять с пятью независимыми базисными векторами. CRT даёт 4×3^5 векторов остатков; допустимые подъёмы и точные гистограммы формируют строгую таблицу. Общий интервальный поиск заданного D использует ту же взвешенную геометрию. Закреплённые классы 15, 41 и 52 имеют индексы 5, 10 и 20 соответственно. Конфигурация, действительно классифицированная как минимальная 52, не имеет меньшей сохраняющей метки трансляционной ячейки.

Решатель возвращает булев ответ для зарядовых гистограмм. Общий модуль при необходимости проверяет разрешённый минимальный период. Явное размеченное перечисление выполняет универсальный `Gen-structures`, а не симметрийно сокращённый поиск гистограмм. Строгие сравнения используются только при выполнении предпосылок; см. общее описание алгоритмов. Ранги характеризуют каноническую матрицу инцидентности, а не измеренное время или число структур.

## Sources and validation / Исходники и проверки

- Production / рабочие модули: [anion / анионный](../../Find-local-balance/HNF/HNF_52_a.cpp), [cation / катионный](../../Find-local-balance/HNF/HNF_52_c.cpp).
- [Original detailed derivation / первоначальный подробный вывод (RU)](../history/Find-local-balance/HNF_52_analysis.md). Historical paths and unrestricted-geometry results are not current CLI instructions / исторические пути и результаты без геометрических исключений не являются актуальными инструкциями CLI.
- [Specialist test report / протокол тестов решателя](../../Find-local-balance/tests/HNF_52_test_results.txt).
- [Current integrated scope / актуальные интеграционные проверки](../validation/TEST_repository_packaging.txt).
