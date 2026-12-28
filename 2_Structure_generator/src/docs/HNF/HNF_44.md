# HNF 44 — parent reference / справочник родителя

[English index](README.md) · [Русский указатель](README_ru.md) · [Algorithms](../ALGORITHMS.md) · [Алгоритмы](../ALGORITHMS_RU.md)

## Geometry and filtering / Геометрия и фильтрация

| Quantity / Величина | Value / Значение |
| --- | --- |
| N per sublattice / на подрешётку | 12 |
| Row HNF / строковая HNF | `1 0 7; 0 1 4; 0 0 12` |
| Total sites / всего позиций | 24 |
| Rank over Q / ранг над Q | 10 |
| Rank over GF(2) / ранг над GF(2) | 8 |
| Rank over GF(3) / ранг над GF(3) | 10 |
| Nullity over Q / размерность ядра над Q | 2 |
| Smith diagonal / диагональ Смита | `1, 1, 1, 1, 1, 1, 1, 1, 8, 8, 0, 0` |
| Canonical anion centre 0, neighbours / соседи анионного центра 0 | `0, 1, 3, 4, 8, 8` |
| Canonical cation centre 0, neighbours / соседи катионного центра 0 | `0, 4, 4, 8, 9, 11` |
| Covered geometric classes / покрываемые геометрические классы | 1, 3, 5, 13, 23, 44 |
| Diagnostic periods / служебные периоды | — |
| `assigned` | 23, 44 |
| Excluded in `assigned` / исключаемые в `assigned` | 1, 3, 5, 13 |
| `exact` | 44 |

The class lists are obtained by executing the current `HNF_filter.cpp` registry. The stencil and exact Smith diagonal are independently calculated from the canonical sites and six offsets of `HNF_geometry.cpp`. Repeated neighbour indices mean multiple bonds; all rows and columns sum to six. Indices start at zero. The specialist's internal ordering can differ from canonical output ordering. `all` accepts the geometric covered set; manual exclusions subtract explicitly selected IDs from that set. Diagnostic IDs are always rejected.

Списки классов получены выполнением реестра актуального `HNF_filter.cpp`. Шаблон и точная диагональ Смита независимо рассчитаны по каноническим позициям и шести смещениям `HNF_geometry.cpp`. Повтор индекса соседа означает кратность связи; суммы всех строк и столбцов равны шести. Индексы начинаются с нуля. Внутренний порядок решателя может отличаться от канонического порядка вывода. `all` допускает геометрически покрываемый набор; ручные исключения вычитают явно выбранные ID из этого набора. Служебные ID всегда исключаются.

## Specialized existence solver (EN)

The strict-neutral branch enumerates nine mod-3 motifs of period three and zero motif sum, their allowed charge lifts and exact local sums. An immutable feasible-key table replaces repeated strict search. Other cases use the fixed cyclic stencil and bounded-memory interval search.

The specialist returns a Boolean for the charge histograms. The common engine then checks the permitted minimum period when necessary. Explicit labelled enumeration uses the universal `Gen-structures` engine, not the specialist's symmetry-reduced histogram search. Strict congruences are used only when their hypotheses hold; see the shared algorithms document. The ranks describe the canonical incidence matrix, not a measured runtime or number of structures.

## Специализированный решатель существования (RU)

Строгая нейтральная ветвь перечисляет девять мотивов mod 3 периода три с нулевой суммой мотива, допустимые подъёмы зарядов и точные локальные суммы. Неизменяемая таблица допустимых ключей заменяет повторный строгий поиск. Остальные случаи используют фиксированный циклический шаблон и интервальный поиск с ограниченной памятью.

Решатель возвращает булев ответ для зарядовых гистограмм. Общий модуль при необходимости проверяет разрешённый минимальный период. Явное размеченное перечисление выполняет универсальный `Gen-structures`, а не симметрийно сокращённый поиск гистограмм. Строгие сравнения используются только при выполнении предпосылок; см. общее описание алгоритмов. Ранги характеризуют каноническую матрицу инцидентности, а не измеренное время или число структур.

## Sources and validation / Исходники и проверки

- Production / рабочие модули: [anion / анионный](../../Find-local-balance/HNF/HNF_44_a.cpp), [cation / катионный](../../Find-local-balance/HNF/HNF_44_c.cpp).
- [Original detailed derivation / первоначальный подробный вывод (RU)](../history/Find-local-balance/HNF_44_analysis.md). Historical paths and unrestricted-geometry results are not current CLI instructions / исторические пути и результаты без геометрических исключений не являются актуальными инструкциями CLI.
- [Specialist test report / протокол тестов решателя](../../Find-local-balance/tests/HNF_44_test_results.txt).
- [Current integrated scope / актуальные интеграционные проверки](../validation/TEST_repository_packaging.txt).
