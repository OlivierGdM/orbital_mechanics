# orbital_mechanics
Orbital mechanics project from the Space engineering MSc in Polimi



### About the modification of provided functions

In order to standardise the organisation of the project repository, the provided functions from `timeConversion.zip` folder were regrouped in a `+time_conversion` package. The functions that call each other were modified to reflect this change, calling the functions found in the new package. 

For example, the line:

```mjd = date2jd(date) - 2400000.5;```

taken from the `date2mjd.m` function is now written:

```mjd = time_conversion.date2jd(date) - 2400000.5;```

Similarly, the other provided functions used in this project were regrouped in the `+om_functions` package, though they were not modified.

