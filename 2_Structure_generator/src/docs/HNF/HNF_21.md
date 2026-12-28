# HNF 21 — parent reference / справочник родителя

[English index](README.md) · [Русский указатель](README_ru.md) · [Algorithms](../ALGORITHMS.md) · [Алгоритмы](../ALGORITHMS_RU.md)

## Geometry and filtering / Геометрия и фильтрация

| Quantity / Величина | Value / Значение |
| --- | --- |
| N per sublattice / на подрешётку | 6 |
| Row HNF / строковая HNF | `1 0 2; 0 1 0; 0 0 6` |
| Total sites / всего позиций | 12 |
| Rank over Q / ранг над Q | 5 |
| Rank over GF(2) / ранг над GF(2) | 5 |
| Rank over GF(3) / ранг над GF(3) | 3 |
| Nullity over Q / размерность ядра над Q | 1 |
| Smith diagonal / диагональ Смита | `1, 1, 1, 3, 9, 0` |
| Canonical anion centre 0, neighbours / соседи анионного центра 0 | `0, 0, 1, 2, 3, 3` |
| Canonical cation centre 0, neighbours / соседи катионного центра 0 | `0, 0, 3, 3, 4, 5` |
| Covered geometric classes / покрываемые геометрические классы | 1, 2, 6, 21 |
| Diagnostic periods / служебные периоды | — |
| `assigned` | 21 |
| Excluded in `assigned` / исключаемые в `assigned` | 1, 2, 6 |
| `exact` | 21 |

The class lists are obtained by executing the current `HNF_filter.cpp` registry. The stencil and exact Smith diagonal are independently calculated from the canonical sites and six offsets of `HNF_geometry.cpp`. Repeated neighbour indices mean multiple bonds; all rows and columns sum to six. Indices start at zero. The specialist's internal ordering can differ from canonical output ordering. `all` accepts the geometric covered set; manual exclusions subtract explicitly selected IDs from that set. Diagnostic IDs are always rejected.

Списки классов получены выполнением реестра актуального `HNF_filter.cpp`. Шаблон и точная диагональ Смита независимо рассчитаны по каноническим позициям и шести смещениям `HNF_geometry.cpp`. Повтор индекса соседа означает кратность связи; суммы всех строк и столбцов равны шести. Индексы начинаются с нуля. Внутренний порядок решателя может отличаться от канонического порядка вывода. `all` допускает геометрически покрываемый набор; ручные исключения вычитают явно выбранные ID из этого набора. Служебные ID всегда исключаются.

## Specialized existence solver (EN)

Opposite pairs contribute with weight two: s[i]=2(q[i]+q[i+3])+q[i+4]+q[i+5] in cyclic specialist order. The exact table minimizes the maximum occupied-centre error over distinct sorted patterns after translation/reflection reduction.

The specialist returns a Boolean for the charge histograms. The common engine then checks the permitted minimum period when necessary. Explicit labelled enumeration uses the universal `Gen-structures` engine, not the specialist's symmetry-reduced histogram search. Strict congruences are used only when their hypotheses hold; see the shared algorithms document. The ranks describe the canonical incidence matrix, not a measured runtime or number of structures.

## Специализированный решатель существования (RU)

Противоположные пары входят с весом два: s[i]=2(q[i]+q[i+3])+q[i+4]+q[i+5] во внутреннем циклическом порядке. Точная таблица минимизирует максимальную ошибку занятых центров по различным отсортированным шаблонам после сокращения по трансляции/отражению.

Решатель возвращает булев ответ для зарядовых гистограмм. Общий модуль при необходимости проверяет разрешённый минимальный период. Явное размеченное перечисление выполняет универсальный `Gen-structures`, а не симметрийно сокращённый поиск гистограмм. Строгие сравнения используются только при выполнении предпосылок; см. общее описание алгоритмов. Ранги характеризуют каноническую матрицу инцидентности, а не измеренное время или число структур.

## Sources and validation / Исходники и проверки

- Production / рабочие модули: [anion / анионный](../../Find-local-balance/HNF/HNF_21_a.cpp), [cation / катионный](../../Find-local-balance/HNF/HNF_21_c.cpp).
- [Original detailed derivation / первоначальный подробный вывод (RU)](../history/Find-local-balance/HNF_21_analysis.md). Historical paths and unrestricted-geometry results are not current CLI instructions / исторические пути и результаты без геометрических исключений не являются актуальными инструкциями CLI.
- [Specialist test report / протокол тестов решателя](../../Find-local-balance/tests/HNF_21_test_results.txt).
- [Current integrated scope / актуальные интеграционные проверки](../validation/TEST_repository_packaging.txt).
