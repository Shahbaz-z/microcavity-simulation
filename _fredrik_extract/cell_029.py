def format_ticks(x, pos):
    """Format ticks to scientific notation with specified number of significant figures"""
    sig_figs = 1  # Change this value to the desired number of significant figures
    if x == 0:
        return "0"
    else:
        return "{:.{}e}".format(x, sig_figs - 1)
    
def Closest_index(value, lst):
    closest_element = None
    min_difference = float('inf')
    closest_index = None

    for index, element in enumerate(lst):
        difference = abs(element - value)
        if difference < min_difference:
            closest_element = element
            min_difference = difference
            closest_index = index

    return closest_index