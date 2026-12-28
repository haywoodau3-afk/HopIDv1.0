# T159 · Clock comparison

The frozen grid has 5 assumed distances, two initial labels, two schedules and 64 expected-occupancy samples per trace. The absolute schedule is common across rates. The scaled schedule is built from each case's true `tau`. Maximum scaled-trace deviation from the 5 Å trace is reported in `clock-attempts.csv` and is at floating-point round-off.

The occupancy-only scaled view cannot identify the common rate scale. When physical timestamps are supplied for the scaled schedule, those timestamps identify the assumed `tau` because the schedule was constructed from it. Absolute-clock occupancy traces distinguish the five assumed rate settings by their curve shape; adding their shared physical timestamps supplies no additional rate information. This is a schedule-information result in a hypothetical model, not a protein kinetic measurement.
