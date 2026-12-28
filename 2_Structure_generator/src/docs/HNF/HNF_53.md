# HNF 53 — parent reference / справочник родителя

[English index](README.md) · [Русский указатель](README_ru.md) · [Algorithms](../ALGORITHMS.md) · [Алгоритмы](../ALGORITHMS_RU.md)

## Geometry and filtering / Геометрия и фильтрация

| Quantity / Величина | Value / Значение |
| --- | --- |
| N per sublattice / на подрешётку | 32 |
| Row HNF / строковая HNF | `2 2 2; 0 4 0; 0 0 4` |
| Total sites / всего позиций | 64 |
| Rank over Q / ранг над Q | 22 |
| Rank over GF(2) / ранг над GF(2) | 16 |
| Rank over GF(3) / ранг над GF(3) | 21 |
| Nullity over Q / размерность ядра над Q | 10 |
| Smith diagonal / диагональ Смита | `1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 6, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0` |
| Canonical anion centre 0, neighbours / соседи анионного центра 0 | `0, 1, 4, 27, 30, 31` |
| Canonical cation centre 0, neighbours / соседи катионного центра 0 | `0, 3, 12, 19, 28, 31` |
| Covered geometric classes / покрываемые геометрические классы | 1, 2, 3, 8, 10, 11, 12, 13, 32, 33, 34, 36, 37, 50, 51, 53 |
| Diagnostic periods / служебные периоды | 54 |
| `assigned` | 1, 2, 3, 8, 10, 11, 12, 13, 32, 33, 34, 36, 37, 50, 51, 53 |
| Excluded in `assigned` / исключаемые в `assigned` | 54 |
| `exact` | 53 |

The class lists are obtained by executing the current `HNF_filter.cpp` registry. The stencil and exact Smith diagonal are independently calculated from the canonical sites and six offsets of `HNF_geometry.cpp`. Repeated neighbour indices mean multiple bonds; all rows and columns sum to six. Indices start at zero. The specialist's internal ordering can differ from canonical output ordering. `all` accepts the geometric covered set; manual exclusions subtract explicitly selected IDs from that set. Diagnostic IDs are always rejected.

Списки классов получены выполнением реестра актуального `HNF_filter.cpp`. Шаблон и точная диагональ Смита независимо рассчитаны по каноническим позициям и шести смещениям `HNF_geometry.cpp`. Повтор индекса соседа означает кратность связи; суммы всех строк и столбцов равны шести. Индексы начинаются с нуля. Внутренний порядок решателя может отличаться от канонического порядка вывода. `all` допускает геометрически покрываемый набор; ручные исключения вычитают явно выбранные ID из этого набора. Служебные ID всегда исключаются.

## Specialized existence solver (EN)

The 32-site parent uses the original octahedral geometry. Strict neutral existence uses 223,701 anion-centred histogram keys and 110 cation-centred keys. For a-centred generation of the catalogue, combine GF(2)/GF(3) kernels by CRT, reduce residue orbits, enumerate allowed +6 lifts and check all local sums; these are existence keys, not raw configurations. General branches retain specialized uniform/single-centre-vacancy paths, modular pruning where justified, Hall domains and opposite-pair restrictions. The additional 13,150 period keys store all possible minimum classes under the strict, neutral, distinct-charge conditions; diagnostic class 54 is always excluded. See the current algorithms document for exactness conditions and table regeneration.

The specialist returns a Boolean for the charge histograms. The common engine then checks the permitted minimum period when necessary. Explicit labelled enumeration uses the universal `Gen-structures` engine, not the specialist's symmetry-reduced histogram search. Strict congruences are used only when their hypotheses hold; see the shared algorithms document. The ranks describe the canonical incidence matrix, not a measured runtime or number of structures.

## Специализированный решатель существования (RU)

Родитель на 32 позициях использует исходную октаэдрическую геометрию. Строгое нейтральное существование определяется 223 701 анионным и 110 катионными ключами гистограмм. При генерации анионного каталога ядра GF(2)/GF(3) объединяются по CRT, сокращаются орбиты остатков, перечисляются допустимые подъёмы +6 и проверяются все локальные суммы; это ключи существования, а не сырые конфигурации. Общие ветви сохраняют специальные однородные/однотипные с вакансиями пути, применимые модульные отсечения, домены Холла и парные ограничения. Дополнительные 13 150 ключей периодов хранят все возможные минимальные классы при строгом нейтральном балансе и различимых зарядах; служебный класс 54 всегда исключён. Условия точности и пересчёт таблиц приведены в актуальном описании алгоритмов.

Решатель возвращает булев ответ для зарядовых гистограмм. Общий модуль при необходимости проверяет разрешённый минимальный период. Явное размеченное перечисление выполняет универсальный `Gen-structures`, а не симметрийно сокращённый поиск гистограмм. Строгие сравнения используются только при выполнении предпосылок; см. общее описание алгоритмов. Ранги характеризуют каноническую матрицу инцидентности, а не измеренное время или число структур.

## Sources and validation / Исходники и проверки

- Production / рабочие модули: [anion / анионный](../../Find-local-balance/HNF/HNF_53_a.cpp), [cation / катионный](../../Find-local-balance/HNF/HNF_53_c.cpp).
- [Original detailed derivation / первоначальный подробный вывод (RU)](../history/Find-local-balance/HNF_53_optimization.md). Historical paths and unrestricted-geometry results are not current CLI instructions / исторические пути и результаты без геометрических исключений не являются актуальными инструкциями CLI.
- [Specialist test report / протокол тестов решателя](../../Find-local-balance/tests/HNF_53_optimization_test_results.txt).
- [Current integrated scope / актуальные интеграционные проверки](../validation/TEST_repository_packaging.txt).
