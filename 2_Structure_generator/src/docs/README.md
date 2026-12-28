# Technical documentation / Техническая документация

[English user guide](../../README.md) · [Русское руководство](../../README_ru.md) · [Examples / Примеры](../../examples/README.md)

## Current architecture and algorithms / Актуальная архитектура и алгоритмы

The documents below describe the current CF32 production code, including the geometric filter and HNF 49/53 period-table optimization. / Документы ниже описывают текущий рабочий код CF32, включая геометрический фильтр и оптимизацию таблиц периодов HNF 49/53.

| Document / Документ | English | Русский |
| --- | --- | --- |
| Module architecture, interfaces, data flow / Архитектура модулей, интерфейсы, поток данных | [ARCHITECTURE.md](ARCHITECTURE.md) | [ARCHITECTURE_RU.md](ARCHITECTURE_RU.md) |
| Mathematical model, exact algorithms and limits / Математическая модель, точные алгоритмы и ограничения | [ALGORITHMS.md](ALGORITHMS.md) | [ALGORITHMS_RU.md](ALGORITHMS_RU.md) |
| All 25 maximal parents: matrices, ranks, stencils, modes, source links / Все 25 родителей: матрицы, ранги, окружения, режимы, ссылки | [HNF reference](HNF/README.md) | [Справочник HNF](HNF/README_ru.md) |
| Documentation audit / Аудит документации | [TEST_technical_docs.txt](validation/TEST_technical_docs.txt) | [TEST_technical_docs.txt](validation/TEST_technical_docs.txt) |

Start with the architecture for source navigation, then read the algorithms for mathematical assumptions and correctness arguments. The parent sheets are bilingual, and link to their original detailed Russian derivations. `history/` is retained for scientific reproducibility; it is not the current usage reference. / Для знакомства с исходниками начните с архитектуры, затем прочитайте алгоритмы и условия корректности. Карточки родителей двуязычные и ссылаются на исходные подробные русскоязычные выводы. `history/` сохраняется для научной воспроизводимости, но не является актуальным руководством по запуску.

## Current reports / Актуальные протоколы

- [TEST_performance_restore.txt](validation/TEST_performance_restore.txt): original performance-restoration verification, including both programs, HNF 49/53 catalogues and regressions / исходный протокол восстановления производительности и регрессионных проверок.
- [TEST_repository_packaging.txt](validation/TEST_repository_packaging.txt): verification of the documentation and relocated files / проверка редакции документации и переноса файлов.
- [PERFORMANCE_RESTORE_RU.md](validation/PERFORMANCE_RESTORE_RU.md): original Russian implementation notes on period-catalogue optimization / исходные технические пояснения об оптимизации. Paths and commands in this report refer to the layout at the time of writing; use the main README for current commands.

## Historical archive / История

[TEST_cf32_scope.txt](validation/TEST_cf32_scope.txt) and [TEST_exact.txt](validation/TEST_exact.txt) document earlier development stages. The module-specific READMEs and specialized HNF analysis notes are kept under `history/` without editing their original technical content. These documents can contain obsolete paths, earlier build arrangements and earlier counts or scopes. Follow the main READMEs for current usage. Original test scripts and reference data are preserved under the corresponding source modules. Older CLI fixtures that assume unrestricted HNF 49/53 geometry are historical, not expected results for the current filter. Their paths were adjusted to `Find-local-balance/tests/fixtures/legacy_examples/` to keep tests and legacy data together.

Файлы [TEST_cf32_scope.txt](validation/TEST_cf32_scope.txt) и [TEST_exact.txt](validation/TEST_exact.txt) описывают предыдущие этапы разработки. Прежние модульные README и специализированные анализы HNF находятся в `history/` без изменения исходного технического содержания. В этих документах могут быть устаревшие пути, команды сборки, числа и геометрические области. Для текущего использования руководствуйтесь корневыми README. Исходные тесты и эталонные данные сохранены в соответствующих модулях. Старые CLI-эталоны неограниченной геометрии HNF 49/53 являются историческими, а не ожидаемыми результатами актуального фильтра. Пути к регрессионным данным исправлены на `Find-local-balance/tests/fixtures/legacy_examples/`.
