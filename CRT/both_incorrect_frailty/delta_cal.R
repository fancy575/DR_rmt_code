largest_obs <- gen_data %>%
  group_by(id) %>%  # Replace 'person_id' with the actual column name for person
  filter(obs_T == max(obs_T)) %>%
  summarise(Delta = Delta[1])  # Handle ties by taking the first Delta

# Calculate the proportion of each Delta
delta_distribution <- largest_obs %>%
  group_by(Delta) %>%
  summarise(count = n()) %>%
  mutate(proportion = count / sum(count))

delta_distribution
