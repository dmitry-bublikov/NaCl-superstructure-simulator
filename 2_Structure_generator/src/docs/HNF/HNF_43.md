# HNF 43 — parent reference / справочник родителя

[English index](README.md) · [Русский указатель](README_ru.md) · [Algorithms](../ALGORITHMS.md) · [Алгоритмы](../ALGORITHMS_RU.md)

## Geometry and filtering / Геометрия и фильтрация

| Quantity / Величина | Value / Значение |
| --- | --- |
| N per sublattice / на подрешётку | 12 |
| Row HNF / строковая HNF | `1 0 1; 0 2 3; 0 0 6` |
| Total sites / всего позиций | 24 |
| Rank over Q / ранг над Q | 7 |
| Rank over GF(2) / ранг над GF(2) | 5 |
| Rank over GF(3) / ранг над GF(3) | 7 |
| Nullity over Q / размерность ядра над Q | 5 |
| Smith diagonal / диагональ Смита | `1, 1, 1, 1, 1, 2, 2, 0, 0, 0, 0, 0` |
| Canonical anion centre 0, neighbours / соседи анионного центра 0 | `0, 1, 2, 6, 7, 8` |
| Canonical cation centre 0, neighbours / соседи катионного центра 0 | `0, 4, 5, 7, 8, 9` |
| Covered geometric classes / покрываемые геометрические классы | 1, 2, 5, 9, 20, 43 |
| Diagnostic periods / служебные периоды | — |
| `assigned` | 5, 9, 20, 43 |
| Excluded in `assigned` / исключаемые в `assigned` | 1, 2 |
| `exact` | 43 |

The class lists are obtained by executing the current `HNF_filter.cpp` registry. The stencil and exact Smith diagonal are independently calculated from the canonical sites and six offsets of `HNF_geometry.cpp`. Repeated neighbour indices mean multiple bonds; all rows and columns sum to six. Indices start at zero. The specialist's internal ordering can differ from canonical output ordering. `all` accepts the geometric covered set; manual exclusions subtract explicitly selected IDs from that set. Diagnostic IDs are always rejected.

Списки классов получены выполнением реестра актуального `HNF_filter.cpp`. Шаблон и точная диагональ Смита независимо рассчитаны по каноническим позициям и шести смещениям `HNF_geometry.cpp`. Повтор индекса соседа означает кратность связи; суммы всех строк и столбцов равны шести. Индексы начинаются с нуля. Внутренний порядок решателя может отличаться от канонического порядка вывода. `all` допускает геометрически покрываемый набор; ручные исключения вычитают явно выбранные ID из этого набора. Служебные ID всегда исключаются.

## Specialized existence solver (EN)

In the specialist's cyclic order, opposite rows are complementary and each row contains one member of each opposite pair. With d[i]=q[i]-q[i+6], s[i]=(Q+(Ad)[i])/2 and s[i+6]=(Q-(Ad)[i])/2 for the 6×6 signed matrix A in the source. Its determinant is 128. Strict neutrality constrains complementary centre pairs; the solver enumerates signed differences and exact histogram pair matchings. General D enumerates distinct absolute-difference multisets, then signed permutations and sorted interval matching.

The specialist returns a Boolean for the charge histograms. The common engine then checks the permitted minimum period when necessary. Explicit labelled enumeration uses the universal `Gen-structures` engine, not the specialist's symmetry-reduced histogram search. Strict congruences are used only when their hypotheses hold; see the shared algorithms document. The ranks describe the canonical incidence matrix, not a measured runtime or number of structures.

## Специализированный решатель существования (RU)

Во внутреннем циклическом порядке противоположные строки комплементарны, каждая строка содержит один элемент каждой противоположной пары. При d[i]=q[i]-q[i+6] имеем s[i]=(Q+(Ad)[i])/2 и s[i+6]=(Q-(Ad)[i])/2 для знаковой матрицы A размера 6×6 в исходнике. Её определитель 128. Строгая нейтральность ограничивает комплементарные пары центров; решатель перебирает знаковые разности и точные парные сопоставления гистограмм. Общий D перечисляет различные мультимножества абсолютных разностей, затем знаковые перестановки и упорядоченное интервальное сопоставление.

Решатель возвращает булев ответ для зарядовых гистограмм. Общий модуль при необходимости проверяет разрешённый минимальный период. Явное размеченное перечисление выполняет универсальный `Gen-structures`, а не симметрийно сокращённый поиск гистограмм. Строгие сравнения используются только при выполнении предпосылок; см. общее описание алгоритмов. Ранги характеризуют каноническую матрицу инцидентности, а не измеренное время или число структур.

## Sources and validation / Исходники и проверки

- Production / рабочие модули: [anion / анионный](../../Find-local-balance/HNF/HNF_43_a.cpp), [cation / катионный](../../Find-local-balance/HNF/HNF_43_c.cpp).
- [Original detailed derivation / первоначальный подробный вывод (RU)](../history/Find-local-balance/HNF_43_analysis.md). Historical paths and unrestricted-geometry results are not current CLI instructions / исторические пути и результаты без геометрических исключений не являются актуальными инструкциями CLI.
- [Specialist test report / протокол тестов решателя](../../Find-local-balance/tests/HNF_43_test_results.txt).
- [Current integrated scope / актуальные интеграционные проверки](../validation/TEST_repository_packaging.txt).
