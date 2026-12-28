# HNF 49 — parent reference / справочник родителя

[English index](README.md) · [Русский указатель](README_ru.md) · [Algorithms](../ALGORITHMS.md) · [Алгоритмы](../ALGORITHMS_RU.md)

## Geometry and filtering / Геометрия и фильтрация

| Quantity / Величина | Value / Значение |
| --- | --- |
| N per sublattice / на подрешётку | 16 |
| Row HNF / строковая HNF | `1 0 3; 0 2 4; 0 0 8` |
| Total sites / всего позиций | 32 |
| Rank over Q / ранг над Q | 10 |
| Rank over GF(2) / ранг над GF(2) | 8 |
| Rank over GF(3) / ранг над GF(3) | 9 |
| Nullity over Q / размерность ядра над Q | 6 |
| Smith diagonal / диагональ Смита | `1, 1, 1, 1, 1, 1, 1, 1, 2, 6, 0, 0, 0, 0, 0, 0` |
| Canonical anion centre 0, neighbours / соседи анионного центра 0 | `0, 1, 4, 8, 11, 12` |
| Canonical cation centre 0, neighbours / соседи катионного центра 0 | `0, 4, 7, 8, 9, 12` |
| Covered geometric classes / покрываемые геометрические классы | 1, 2, 3, 8, 11, 13, 28, 34, 49 |
| Diagnostic periods / служебные периоды | 55 |
| `assigned` | 28, 49 |
| Excluded in `assigned` / исключаемые в `assigned` | 1, 2, 3, 8, 11, 13, 34, 55 |
| `exact` | 49 |

The class lists are obtained by executing the current `HNF_filter.cpp` registry. The stencil and exact Smith diagonal are independently calculated from the canonical sites and six offsets of `HNF_geometry.cpp`. Repeated neighbour indices mean multiple bonds; all rows and columns sum to six. Indices start at zero. The specialist's internal ordering can differ from canonical output ordering. `all` accepts the geometric covered set; manual exclusions subtract explicitly selected IDs from that set. Diagnostic IDs are always rejected.

Списки классов получены выполнением реестра актуального `HNF_filter.cpp`. Шаблон и точная диагональ Смита независимо рассчитаны по каноническим позициям и шести смещениям `HNF_geometry.cpp`. Повтор индекса соседа означает кратность связи; суммы всех строк и столбцов равны шести. Индексы начинаются с нуля. Внутренний порядок решателя может отличаться от канонического порядка вывода. `all` допускает геометрически покрываемый набор; ручные исключения вычитают явно выбранные ID из этого набора. Служебные ID всегда исключаются.

## Specialized existence solver (EN)

The quotient is Z2 × Z8. Opposite-layer pairs split into two groups of four. For their group totals E,O, attainable signed difference sums t,u and opposite-group pair sums x, the local sums are (E±t)/2+x_odd and (O±u)/2+x_even. Pair histograms and attainable differences are cached; exact strict keys and general matching follow. The common period table adds 420 even-histogram keys with all possible minimum classes (strict neutral, distinguishable charges only). Diagnostic class 55 is always excluded.

The specialist returns a Boolean for the charge histograms. The common engine then checks the permitted minimum period when necessary. Explicit labelled enumeration uses the universal `Gen-structures` engine, not the specialist's symmetry-reduced histogram search. Strict congruences are used only when their hypotheses hold; see the shared algorithms document. The ranks describe the canonical incidence matrix, not a measured runtime or number of structures.

## Специализированный решатель существования (RU)

Фактор-группа Z2 × Z8. Пары противоположных слоёв делятся на две группы по четыре. Для сумм групп E,O, достижимых знаковых сумм разностей t,u и парных сумм x противоположной группы локальные суммы равны (E±t)/2+x_odd и (O±u)/2+x_even. Кешируются парные гистограммы и достижимые разности; далее точные строгие ключи и общее сопоставление. Общая таблица периодов добавляет 420 ключей чётных гистограмм со всеми возможными минимальными классами (строгая нейтральность, различимые заряды). Служебный класс 55 всегда исключён.

Решатель возвращает булев ответ для зарядовых гистограмм. Общий модуль при необходимости проверяет разрешённый минимальный период. Явное размеченное перечисление выполняет универсальный `Gen-structures`, а не симметрийно сокращённый поиск гистограмм. Строгие сравнения используются только при выполнении предпосылок; см. общее описание алгоритмов. Ранги характеризуют каноническую матрицу инцидентности, а не измеренное время или число структур.

## Sources and validation / Исходники и проверки

- Production / рабочие модули: [anion / анионный](../../Find-local-balance/HNF/HNF_49_a.cpp), [cation / катионный](../../Find-local-balance/HNF/HNF_49_c.cpp).
- [Original detailed derivation / первоначальный подробный вывод (RU)](../history/Find-local-balance/HNF_49_analysis.md). Historical paths and unrestricted-geometry results are not current CLI instructions / исторические пути и результаты без геометрических исключений не являются актуальными инструкциями CLI.
- [Specialist test report / протокол тестов решателя](../../Find-local-balance/tests/HNF_49_test_results.txt).
- [Current integrated scope / актуальные интеграционные проверки](../validation/TEST_repository_packaging.txt).
