# City data

`worldcities.csv` is the World Cities Database **Basic** edition by
[SimpleMaps](https://simplemaps.com/data/world-cities), licensed under
[Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/).
See the [provider's license](https://simplemaps.com/data/license).

Refreshed manually on **2026-12-06**. The snapshot contains 50,250 cities;
424 records have no population value. Reported populations are in decreasing
order. Coordinates are in degrees.

For future refreshes, use the official Basic download and preserve its columns,
including `city_ascii`, `lat`, `lng`, and `population`. Keep rows ordered by
decreasing population because population-center selection follows file order.
Record any sorting or other modifications here.

The package uses this fixed snapshot without automatic updates. Its SHA-256 is:

```text
604c7105c129a2547310cdfc208873b3946c42a819e762e35722fba203f9cdcf
```

Update the date and checksum after replacement (`sha256sum data/worldcities.csv`).
