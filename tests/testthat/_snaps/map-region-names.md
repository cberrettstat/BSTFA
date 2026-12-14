# invalid region names give a clear error with a suggestion

    Code
      plot(out.sim, type = "map", map = TRUE, state = TRUE, location = "UT", fine = 10)
    Condition
      Error:
      ! No region named 'UT' was found in the state map database. Region names are lowercase full names, e.g. 'utah'.

---

    Code
      plot(out.sim, type = "map", map = TRUE, state = TRUE, location = "Utah", fine = 10)
    Condition
      Error:
      ! No region named 'Utah' was found in the state map database. Did you mean 'utah'? Region names are lowercase full names.

---

    Code
      plot(out.sim, type = "map", map = TRUE, state = TRUE, location = "nabraska",
        fine = 10)
    Condition
      Error:
      ! No region named 'nabraska' was found in the state map database. Closest matches: 'nebraska'.

# missing region name gives a clear error

    Code
      plot(out.sim, type = "map", map = TRUE, state = TRUE, fine = 10)
    Condition
      Error:
      ! When map=TRUE, 'location' must be a region name, such as 'utah' (state maps) or 'france' (world maps).

