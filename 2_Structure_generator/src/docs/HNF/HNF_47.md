# HNF 47 — parent reference / справочник родителя

[English index](README.md) · [Русский указатель](README_ru.md) · [Algorithms](../ALGORITHMS.md) · [Алгоритмы](../ALGORITHMS_RU.md)

## Geometry and filtering / Геометрия и фильтрация

| Quantity / Величина | Value / Значение |
| --- | --- |
| N per sublattice / на подрешётку | 13 |
| Row HNF / строковая HNF | `1 0 3; 0 1 5; 0 0 13` |
| Total sites / всего позиций | 26 |
| Rank over Q / ранг над Q | 13 |
| Rank over GF(2) / ранг над GF(2) | 12 |
| Rank over GF(3) / ранг над GF(3) | 6 |
| Nullity over Q / размерность ядра над Q | 0 |
| Smith diagonal / диагональ Смита | `1, 1, 1, 1, 1, 1, 3, 3, 3, 3, 3, 3, 6` |
| Canonical anion centre 0, neighbours / соседи анионного центра 0 | `0, 1, 4, 8, 11, 12` |
| Canonical cation centre 0, neighbours / соседи катионного центра 0 | `0, 1, 2, 5, 9, 12` |
| Covered geometric classes / покрываемые геометрические классы | 1, 47 |
| Diagnostic periods / служебные периоды | — |
| `assigned` | 47 |
| Excluded in `assigned` / исключаемые в `assigned` | 1 |
| `exact` | 47 |

The class lists are obtained by executing the current `HNF_filter.cpp` registry. The stencil and exact Smith diagonal are independently calculated from the canonical sites and six offsets of `HNF_geometry.cpp`. Repeated neighbour indices mean multiple bonds; all rows and columns sum to six. Indices start at zero. The specialist's internal ordering can differ from canonical output ordering. `all` accepts the geometric covered set; manual exclusions subtract explicitly selected IDs from that set. Diagnostic IDs are always rejected.

Списки классов получены выполнением реестра актуального `HNF_filter.cpp`. Шаблон и точная диагональ Смита независимо рассчитаны по каноническим позициям и шести смещениям `HNF_geometry.cpp`. Повтор индекса соседа означает кратность связи; суммы всех строк и столбцов равны шести. Индексы начинаются с нуля. Внутренний порядок решателя может отличаться от канонического порядка вывода. `all` допускает геометрически покрываемый набор; ручные исключения вычитают явно выбранные ID из этого набора. Служебные ID всегда исключаются.

## Specialized existence solver (EN)

The 13-site matrix is invertible over Q; GF(2) has constant parity, GF(3) has seven free residues and six pivot residues. Enumerate all CRT possibilities and allowed lifts for the strict table. The general branch explores labelled charge multiplicities with exact interval bounds.

The specialist returns a Boolean for the charge histograms. The common engine then checks the permitted minimum period when necessary. Explicit labelled enumeration uses the universal `Gen-structures` engine, not the specialist's symmetry-reduced histogram search. Strict congruences are used only when their hypotheses hold; see the shared algorithms document. The ranks describe the canonical incidence matrix, not a measured runtime or number of structures.

## Специализированный решатель существования (RU)

13-позиционная матрица обратима над Q; GF(2) имеет общую чётность, GF(3) — семь свободных и шесть ведущих остатков. Для строгой таблицы перечисляются все варианты CRT и допустимые подъёмы. Общая ветвь перебирает зарядовые кратности с точными интервальными границами.

Решатель возвращает булев ответ для зарядовых гистограмм. Общий модуль при необходимости проверяет разрешённый минимальный период. Явное размеченное перечисление выполняет универсальный `Gen-structures`, а не симметрийно сокращённый поиск гистограмм. Строгие сравнения используются только при выполнении предпосылок; см. общее описание алгоритмов. Ранги характеризуют каноническую матрицу инцидентности, а не измеренное время или число структур.

## Sources and validation / Исходники и проверки

- Production / рабочие модули: [anion / анионный](../../Find-local-balance/HNF/HNF_47_a.cpp), [cation / катионный](../../Find-local-balance/HNF/HNF_47_c.cpp).
- [Original detailed derivation / первоначальный подробный вывод (RU)](../history/Find-local-balance/HNF_47_analysis.md). Historical paths and unrestricted-geometry results are not current CLI instructions / исторические пути и результаты без геометрических исключений не являются актуальными инструкциями CLI.
- [Specialist test report / протокол тестов решателя](../../Find-local-balance/tests/HNF_47_test_results.txt).
- [Current integrated scope / актуальные интеграционные проверки](../validation/TEST_repository_packaging.txt).
