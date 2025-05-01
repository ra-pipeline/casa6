from __future__ import absolute_import
import unittest
import inspect
import re
import abc

from casatasks import casalog

def skipUnlessHasParam(param):
    """
    Decorator to skip a test unless the given parameter(s) exist for the task.

    Parameters
    ----------
    param : str or list
        The parameter name or list of parameter names to check for existence in the task's signature.

    Returns
    -------
    decorator : function
        A decorator that skips the test if the parameter(s) are not present.
    """
    def wrapper(func):
        import functools
        @functools.wraps(func)
        def _wrapper(*args, **kwargs):
            # Get the task's argument names
            task = args[0].task
            task_args = inspect.getargs(task.__call__.__code__).args

            if isinstance(param, str):
                condition = param in task_args
                reason = '%s doesn\'t have parameter \'%s\'' % (str(task), param)
            else:
                # param is expected to be a list of parameter names
                condition = all([p in task_args for p in param])
                reason = '%s doesn\'t have parameter %s' % (task.__name__, map(lambda x: '\'' + str(x) + '\'', param))
            # Use unittest.skipUnless to skip test if condition is not met
            return unittest.skipUnless(condition, reason)(func)(*args, **kwargs)
        return _wrapper
    return wrapper

def skipIfNoChannelSelection(func):
    """
    Decorator to skip a test if the task does not accept channel selection
    (e.g., in the 'spw' parameter).

    Parameters
    ----------
    func : function
        The test function to wrap.

    Returns
    -------
    decorator : function
        A decorator that skips the test if spw_channel_selection is False.
    """
    import functools
    @functools.wraps(func)
    def wrapper(*args, **kwargs):
        # Check if the test class indicates that channel selection is supported
        task = args[0].task
        condition = args[0].spw_channel_selection
        reason = '%s doens\'nt accept channel selection on parameter spw' % (task.__name__)
        return unittest.skipUnless(condition, reason)(func)(*args, **kwargs)
    return wrapper

class SelectionSyntaxTest(unittest.TestCase):
    """
    Base class for data selection syntax unit tests.

    All test methods are defined in this class, but all fail by default.
    Subclasses must override and implement the necessary tests. Unnecessary
    tests will be automatically skipped if the task does not support the
    corresponding selection parameter.

    In test implementations, it is recommended to use the `run_task` method
    instead of running the task directly. This method checks whether the test
    is properly implemented in terms of its intent and validates the input
    selection string syntax.
    """
    __metaclass__ = abc.ABCMeta
    
    infile = None  # Input file for the test, to be defined by subclasses

    @property
    @abc.abstractmethod
    def task(self):
        """
        Abstract property for the CASA task under test.

        Returns
        -------
        function
            The CASA task function object to be tested.
        """
        return None

    @property
    @abc.abstractmethod
    def spw_channel_selection(self):
        """
        Abstract property indicating if the task supports channel selection in 'spw'.

        Returns
        -------
        bool
            True if the task accepts channel selection in the 'spw' parameter,
            False otherwise.
        """
        return None

    ### field selection syntax test ###
    @skipUnlessHasParam('field')
    def test_field_value_default(self):
        """test_field_value_default: Test default value for field"""
        self._default_test()
        
    @skipUnlessHasParam('field')
    def test_field_id_exact(self):
        """test_field_id_exact: Test field selection by id"""
        self._default_test()
        
    @skipUnlessHasParam('field')
    def test_field_id_lt(self):
        """test_field_id_lt: Test field selection by id (<N)"""
        self._default_test()

    @skipUnlessHasParam('field')
    def test_field_id_gt(self):
        """test_field_id_gt: Test field selection by id (>N)"""
        self._default_test()

    @skipUnlessHasParam('field')
    def test_field_id_range(self):
        """test_field_id_range: Test field selection by id ('N~M')"""
        self._default_test()

    @skipUnlessHasParam('field')
    def test_field_id_list(self):
        """test_field_id_list: Test field selection by id ('N,M')"""
        self._default_test()

    @skipUnlessHasParam('field')
    def test_field_id_exprlist(self):
        """test_field_id_exprlist: Test field selection by id ('EXPR0,EXPR1')"""
        self._default_test()

    @skipUnlessHasParam('field')
    def test_field_value_exact(self):
        """test_field_value_exact: Test field selection by name"""
        self._default_test()

    @skipUnlessHasParam('field')
    def test_field_value_pattern(self):
        """test_field_value_pattern: Test field selection by pattern match"""
        self._default_test()

    @skipUnlessHasParam('field')
    def test_field_value_list(self):
        """test_field_value_list: Test field selection by name list"""
        self._default_test()

    @skipUnlessHasParam('field')
    def test_field_mix_exprlist(self):
        """test_field_mix_list: Test field selection by name and id"""
        self._default_test()

    ### spw selection syntax test ###
    @skipUnlessHasParam('spw')
    def test_spw_id_default(self):
        """test_spw_id_default: Test default value for spw"""
        self._default_test()
        
    @skipUnlessHasParam('spw')
    def test_spw_id_exact(self):
        """test_spw_id_exact: Test spw selection by id ('N')"""
        self._default_test()
        
    @skipUnlessHasParam('spw')
    def test_spw_id_lt(self):
        """test_spw_id_lt: Test spw selection by id ('<N')"""
        self._default_test()

    @skipUnlessHasParam('spw')
    def test_spw_id_gt(self):
        """test_spw_id_lt: Test spw selection by id ('>N')"""
        self._default_test()

    @skipUnlessHasParam('spw')
    def test_spw_id_range(self):
        """test_spw_id_range: Test spw selection by id ('N~M')"""
        self._default_test()

    @skipUnlessHasParam('spw')
    def test_spw_id_list(self):
        """test_spw_id_list: Test spw selection by id ('N,M')"""
        self._default_test()

    @skipUnlessHasParam('spw')
    def test_spw_id_exprlist(self):
        """test_spw_id_exprlist: Test spw selection by id ('EXP0,EXP1')"""
        self._default_test()

    @skipUnlessHasParam('spw')
    def test_spw_id_pattern(self):
        """test_spw_id_pattern: Test spw selection by wildcard"""
        self._default_test()

    @skipUnlessHasParam('spw')
    def test_spw_value_frequency(self):
        """test_spw_value_frequency: Test spw selection by frequency range ('FREQ0~FREQ1')"""
        self._default_test()

    @skipUnlessHasParam('spw')
    def test_spw_value_velocity(self):
        """test_spw_value_velocity: Test spw selection by velocity range ('VEL0~VEL1')"""
        self._default_test()

    @skipUnlessHasParam('spw')
    def test_spw_mix_exprlist(self):
        """test_spw_mix_exprlist: Test spw selection by id and frequency/velocity range"""
        self._default_test()

    ### spw (channel) selection syntax test ###
    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_default_channel(self):
        """test_spw_id_default_channel: Test spw selection with channel range (':CH0~CH1')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_default_frequency(self):
        """test_spw_id_default_frequency: Test spw selection with channel range (':FREQ0~FREQ1')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_default_velocity(self):
        """test_spw_id_default_velocity: Test spw selection with channel range (':VEL0~VEL1')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_default_list(self):
        """test_spw_id_default_list: Test spw selection with multiple channel range (':CH0~CH1;CH2~CH3')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_exact_channel(self):
        """test_spw_id_exact_channel: Test spw selection with channel range ('N:CH0~CH1')"""
        self._default_test()
        
    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_exact_frequency(self):
        """test_spw_id_exact_frequency: Test spw selection with channel range ('N:FREQ0~FREQ1')"""
        self._default_test()
        
    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_exact_velocity(self):
        """test_spw_id_exact_velocity: Test spw selection with channel range ('N:VEL0~VEL1')"""
        self._default_test()
        
    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_exact_list(self):
        """test_spw_id_exact_list: Test spw selection with channel range ('N:CH0~CH1;CH2~CH3')"""
        self._default_test()
        
    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_pattern_channel(self):
        """test_spw_id_pattern_channel: Test spw selection with channel range ('*:CH0~CH1')"""
        self._default_test()
        
    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_pattern_frequency(self):
        """test_spw_id_pattern_frequency: Test spw selection with channel range ('*:FREQ0~FREQ1')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_pattern_velocity(self):
        """test_spw_id_pattern_velocity: Test spw selection with channel range ('*:VEL0~VEL1')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_pattern_list(self):
        """test_spw_id_pattern_list: Test spw selection with channel range ('*:CH0~CH1;CH2~CH3')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_value_frequency_channel(self):
        """test_spw_value_frequency_channel: Test spw selection with channel range ('FREQ0~FREQ1:CH0~CH1')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_value_frequency_frequency(self):
        """test_spw_value_frequency_frequency: Test spw selection with channel range ('FREQ0~FREQ1:FREQ2~FREQ3')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_value_frequency_velocity(self):
        """test_spw_value_frequency_velocity: Test spw selection with channel range ('FREQ0~FREQ1:VEL0~VEL1')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_value_frequency_list(self):
        """test_spw_value_frequency_list: Test spw selection with channel range ('FREQ0~FREQ1:CH0~CH1;CH2~CH3')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_value_velocity_channel(self):
        """test_spw_value_velocity_channel: Test spw selection with channel range ('VEL0~VEL1:CH0~CH1')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_value_velocity_frequency(self):
        """test_spw_value_velocity_frequency: Test spw selection with channel range ('VEL0~VEL1:FREQ0~FREQ1')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_value_velocity_velocity(self):
        """test_spw_value_velocity_velocity: Test spw selection with channel range ('VEL0~VEL1:VEL2~VEL3')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_value_velocity_list(self):
        """test_spw_value_velocity_list: Test spw selection with channel range ('VEL0~VEL1:CH0~CH1;CH2~CH3')"""
        self._default_test()

    @skipIfNoChannelSelection
    @skipUnlessHasParam('spw')
    def test_spw_id_list_channel(self):
        """test_spw_id_list_channel: Test spw selection with channnel range ('ID0:CH0~CH1,ID1:CH2~CH3')"""
        self._default_test()
        
    ### timerange selection syntax test ###
    @skipUnlessHasParam('timerange')
    def test_timerange_value_default(self):
        """test_timerange_value_default: Test default value for timerange"""
        self._default_test()
        
    @skipUnlessHasParam('timerange')
    def test_timerange_value_exact(self):
        """test_timerange_value_exact: Test timerange selection by syntax 'T0'"""
        self._default_test()

    @skipUnlessHasParam('timerange')
    def test_timerange_value_range(self):
        """test_timerange_value_range: Test timerange selection by syntax 'T0~T1'"""
        self._default_test()

    @skipUnlessHasParam('timerange')
    def test_timerange_value_lt(self):
        """test_timerange_value_lt: Test timerange selection by syntax '<T0'"""
        self._default_test()

    @skipUnlessHasParam('timerange')
    def test_timerange_value_gt(self):
        """test_timerange_value_gt: Test timerange selection by syntax '>T0'"""
        self._default_test()

    @skipUnlessHasParam('timerange')
    def test_timerange_value_interval(self):
        """test_timerange_value_interval: Test timerange selection by syntax 'T0+dT'"""
        self._default_test()

    ### scan selection syntax test ###
    @skipUnlessHasParam('scan')
    def test_scan_id_default(self):
        """test_scan_id_default: Test default value for scan"""
        self._default_test()
        
    @skipUnlessHasParam('scan')
    def test_scan_id_exact(self):
        """test_scan_id_exact: Test scan selection by id ('N')"""
        self._default_test()
        
    @skipUnlessHasParam('scan')
    def test_scan_id_lt(self):
        """test_scan_id_lt: Test scan selection by id ('<N')"""
        self._default_test()

    @skipUnlessHasParam('scan')
    def test_scan_id_gt(self):
        """test_scan_id_gt: Test scan selection by id ('>N')"""
        self._default_test()

    @skipUnlessHasParam('scan')
    def test_scan_id_range(self):
        """test_scan_id_range: Test scan selection by id ('N~M')"""
        self._default_test()

    @skipUnlessHasParam('scan')
    def test_scan_id_list(self):
        """test_scan_id_list: Test scan selection by id ('N,M')"""
        self._default_test()

    @skipUnlessHasParam('scan')
    def test_scan_id_exprlist(self):
        """test_scan_id_exprlist: Test scan selection by id ('EXP0,EXP1')"""
        self._default_test()

    ### pol selection syntax test ###
    @skipUnlessHasParam('pol')
    def test_pol_id_default(self):
        """test_pol_id_default: Test default value for pol"""
        self._default_test()
        
    @skipUnlessHasParam('pol')
    def test_pol_id_exact(self):
        """test_pol_id_exact: Test pol selection by id ('N')"""
        self._default_test()
        
    @skipUnlessHasParam('pol')
    def test_pol_id_lt(self):
        """test_pol_id_lt: Test pol selection by id ('<N')"""
        self._default_test()

    @skipUnlessHasParam('pol')
    def test_pol_id_gt(self):
        """test_pol_id_gt: Test pol selection by id ('>N')"""
        self._default_test()

    @skipUnlessHasParam('pol')
    def test_pol_id_range(self):
        """test_pol_id_range: Test pol selection by id ('N~M')"""
        self._default_test()

    @skipUnlessHasParam('pol')
    def test_pol_id_list(self):
        """test_pol_id_list: Test pol selection by id ('N,M')"""
        self._default_test()

    @skipUnlessHasParam('pol')
    def test_pol_id_exprlist(self):
        """test_pol_id_exprlist: Test pol selection by id ('EXP0,EXP1')"""
        self._default_test()

    ### beam selection syntax test ###
    @skipUnlessHasParam('beam')
    def test_beam_id_default(self):
        """test_beam_id_default: Test default value for beam"""
        self._default_test()
        
    @skipUnlessHasParam('beam')
    def test_beam_id_exact(self):
        """test_beam_id_exact: Test beam selection by id ('N')"""
        self._default_test()
        
    @skipUnlessHasParam('beam')
    def test_beam_id_lt(self):
        """test_beam_id_lt: Test beam selection by id ('<N')"""
        self._default_test()

    @skipUnlessHasParam('beam')
    def test_beam_id_gt(self):
        """test_beam_id_gt: Test beam selection by id ('>N')"""
        self._default_test()

    @skipUnlessHasParam('beam')
    def test_beam_id_range(self):
        """test_beam_id_range: Test beam selection by id ('N~M')"""
        self._default_test()

    @skipUnlessHasParam('beam')
    def test_beam_id_list(self):
        """test_beam_id_list: Test beam selection by id ('N,M')"""
        self._default_test()

    @skipUnlessHasParam('beam')
    def test_beam_id_exprlist(self):
        """test_beam_exprlist: Test beam selection by id ('EXP0,EXP1')"""
        self._default_test()

    def _default_test(self):
        """
        Default test method that always fails.

        This method is called by all test stubs to indicate that the test
        must be implemented by subclasses.
        """
        # Get the current test function name for reporting
        func_name = self._get_test_name()
        self.fail('You have to implement %s!' % (func_name))

    def _get_test_name(self, regular_test=True):
        """
        Get the name of the current test function from the call stack.

        Parameters
        ----------
        regular_test : bool, optional
            If True, restricts the search to standard test method names.

        Returns
        -------
        test_name : str
            The name of the current test method.
        """
        stack = inspect.stack()
        func_name_list = [s[3] for s in stack]
        index = 0
        # Determine the regex pattern for test function names
        if regular_test:
            pattern = '^test_[a-z]+_(id|value|mix)_[a-z]+(_[a-z]+)?$'
        else:
            pattern = '^test.+$'
        # Search the stack for the first function matching the pattern
        while index < len(func_name_list) \
                and re.match(pattern, func_name_list[index]) is None:
            index += 1
        if index < len(func_name_list):
            test_name = func_name_list[index]
            return test_name
        else:
            self.fail('Failed to get test name')

    def _get_pattern(self, ptype, psubtype, channel_selection=None):
        """
        Generate a regex pattern string for validating selection syntax.

        This helper is used to check if the provided selection string
        matches the expected selection syntax for a given parameter type
        and subtype.

        Parameters
        ----------
        ptype : str
            The selection type ('id', 'value', etc.).
        psubtype : str
            The selection subtype ('exact', 'lt', 'range', etc.).
        channel_selection : str or None, optional
            If not None, indicates channel selection is involved in the syntax.

        Returns
        -------
        pattern : str
            The regex pattern string to match the expected selection syntax.
        """
        # Default pattern matches any non-empty string
        pattern = '.+$'
        # Handle mixed selection string with id and string (e.g., exprlist)
        if psubtype == 'exprlist':
            pattern = '^.+(\,.+)+$'
        else:
            if ptype == 'id':
                # ID-based selection patterns
                if psubtype == 'exact':
                    pattern = '^[0-9]+$'
                elif psubtype == 'lt':
                    pattern = '^<[0-9]+$'
                elif psubtype == 'gt':
                    pattern = '^>[0-9]+$'
                elif psubtype == 'range':
                    pattern = '^[0-9]+~[0-9]+$'
                elif psubtype == 'list':
                    pattern = '^[0-9]+(\,[0-9]+)+$'
            elif ptype == 'value':
                # Value-based selection patterns
                if psubtype == 'exact':
                    pattern = '^[^*]+$'
                elif psubtype == 'pattern':
                    pattern = '^.*(\*.*)+$'
                elif psubtype == 'range':
                    pattern = '^[^*]+~[^*]+$'
                elif psubtype == 'frequency':
                    # Frequency range pattern, e.g., '1.4GHz~1.7GHz'
                    pattern = '^[0-9.]+([eE]-?[0-9]+)?([kMG]?Hz)?~[0-9.]+([eE]-?[0-9]+)?[kMG]?Hz$'
                elif psubtype == 'velocity':
                    # Velocity range pattern, e.g., '-100km/s~100km/s'
                    pattern = '^-?[0-9.]+([eE]-?[0-9]+)?(k?m/s)?~-?[0-9.]+([eE]-?[0-9]+)?k?m/s$'
                elif psubtype == 'lt':
                    pattern = '^<[^*]+$'
                elif psubtype == 'gt':
                    pattern = '^>[^*]+$'
                elif psubtype == 'interval':
                    pattern = '^[^*]+\+[^*]+$'
        # Channel selection modifies the pattern to account for channel syntax
        if channel_selection is not None:
            if psubtype == 'list':
                # For list subtype, generalize numeric pattern for channel syntax
                pattern = pattern.replace('[0-9]', '.')
            elif psubtype != 'default':
                # Append channel range to the pattern for non-default subtypes
                pattern = pattern.replace('$', ':.+~.+$')
        return pattern

    def run_task(self, **kwargs):
        """
        Run the CASA task with selection parameter checks and value validation.

        This method is intended to be used in test methods to ensure that
        selection parameters are present and their values match the expected
        selection syntax.

        Parameters
        ----------
        **kwargs : dict
            Keyword arguments to pass to the CASA task.

        Returns
        -------
        result : any
            The result returned by the CASA task.

        Notes
        -----
        - Checks that the relevant selection parameter is provided (unless testing the default).
        - Validates the syntax of the parameter value using a regex pattern.
        - Executes the task and returns the result.
        """
        # Get the current test function name
        func_name = self._get_test_name()
        casalog.post('func_name=\'%s\'' % (func_name), priority='DEBUG')
        func_name_elements = func_name.split('_')
        param, ptype, psubtype = func_name_elements[1:4]
        # Determine if channel selection is involved in the test
        if len(func_name_elements) > 4:
            channel_selection = func_name_elements[4]
        else:
            channel_selection = None
        casalog.post('%s: channel_selection=%s' % (func_name, channel_selection))

        # Test 1: The target parameter must be set unless this is a 'default' test.
        # If not set when required, fail the test.
        if psubtype != 'default' or channel_selection is not None:
            self.assertIn(param, kwargs.keys(),
                          msg='parameter \'%s\' must be specified' % (param))

        # Test 2: The value for the target parameter must match the expected regex pattern.
        # For 'default' subtype, parameter should be missing or empty.
        if psubtype == 'default' and channel_selection is None:
            self.assertTrue((param not in kwargs.keys()) or len(kwargs[param]) == 0,
                            msg='parameter \'%s\' must be default' % (param))
        else:
            # Validate parameter value against selection pattern
            param_value = kwargs[param]
            pattern = self._get_pattern(ptype, psubtype, channel_selection)
            casalog.post('%s: pattern=\'%s\', param_value=\'%s\'' % (func_name, pattern, param_value),
                         priority='DEBUG')
            if pattern is not None:
                self.assertNotEqual(re.match(pattern, param_value), None,
                                    msg='parameter \'%s\' gets invalid value \'%s\'' % (param, param_value))
        
        # Key step: execute the CASA task with the provided parameters
        d = kwargs.copy()
        # Optionally, could log the full task string for debugging
        # task_string = '%s(%s)' % (self.task.__name__, ','.join(['%s=\'%s\'' % (k, v) for (k, v) in d.items()]))
        # print('executing %s' % (task_string))
        result = self.task(**d)

        # Return the result of the CASA task
        return result
